use mimalloc::MiMalloc;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

use std::fs::File;
use std::io;
use std::io::{BufReader, BufWriter, Read, Write};

use clap::{Arg, ArgAction, Command};

use rsearch::dust::{Style, dust, hard_mask_lowercase};
use rsearch::fastx::{Chunk, Format, Reader};
use rsearch::threads::{Workers, threads, threads_args};
use rsearch::writer::Writer;

/// The records a worker masks at once.
const CHUNK: usize = 1000;

/// prints a warning, which may hold bytes that are not UTF-8.
fn warn(message: &[u8]) {
    let mut stderr = io::stderr().lock();
    let _ = stderr
        .write_all(b"Warning: ")
        .and_then(|()| stderr.write_all(message))
        .and_then(|()| stderr.write_all(b"\n"));
}

/// prints an error and exits.
fn fail(message: &str) -> ! {
    eprintln!("Error: {message}");
    std::process::exit(1);
}

/// What is done to each sequence.
#[derive(Clone, Copy)]
enum Masking {
    Dust(Style),
    LowercaseToN,
    Clear,
}

impl Masking {
    fn apply(self, seq: &mut [u8]) {
        match self {
            Masking::Dust(style) => dust(seq, style),
            Masking::LowercaseToN => hard_mask_lowercase(seq),
            Masking::Clear => seq.make_ascii_uppercase(),
        }
    }
}

fn main() {
    let matches = threads_args(
        Command::new("lcmask")
            .about("Mask low-complexity regions with DUST.")
            .long_about(
                "Mask low-complexity regions with DUST.\n\n\
             By default the sequence is upper-cased and each low-complexity region \
             lower-cased (soft masking). With --hard each region becomes N instead and \
             the rest keeps its case; with --hard --no-dust only the lowercase residues \
             already there become N. --clear upper-cases every residue, unmasking it. \
             Headers and FASTQ scores are written unchanged, in the input format, FASTA \
             unwrapped.",
            )
            .arg(
                Arg::new("in")
                    .short('i')
                    .long("in")
                    .value_name("INPUT")
                    .help("Input FASTA or FASTQ file, default to stdin"),
            )
            .arg(
                Arg::new("out")
                    .short('o')
                    .long("out")
                    .value_name("OUTPUT")
                    .help("Output file in the input format, default to stdout"),
            )
            .arg(
                Arg::new("hard")
                    .long("hard")
                    .action(ArgAction::SetTrue)
                    .help("Mask with N instead of lowercase"),
            )
            .arg(
                Arg::new("no-dust")
                    .long("no-dust")
                    .action(ArgAction::SetTrue)
                    .requires("hard")
                    .help("Skip DUST: hard-mask only the lowercase residues already there"),
            )
            .arg(
                Arg::new("clear")
                    .long("clear")
                    .action(ArgAction::SetTrue)
                    .conflicts_with_all(["hard", "no-dust"])
                    .help("Upper-case every residue, clearing any masking"),
            ),
    )
    .get_matches();

    let masking = if matches.get_flag("clear") {
        Masking::Clear
    } else if matches.get_flag("no-dust") {
        Masking::LowercaseToN
    } else if matches.get_flag("hard") {
        Masking::Dust(Style::Hard)
    } else {
        Masking::Dust(Style::Soft)
    };

    let fin: Box<dyn Read> = match matches.get_one::<String>("in").map(String::as_str) {
        Some(f) => {
            Box::new(File::open(f).unwrap_or_else(|e| fail(&format!("cannot open {f}: {e}"))))
        }
        None => Box::new(io::stdin()),
    };
    let mut reader = Reader::new(BufReader::new(fin));
    let format = reader.format().unwrap_or_else(|e| fail(&e.to_string()));

    let fout: Box<dyn Write> = match matches.get_one::<String>("out").map(String::as_str) {
        Some(f) => {
            Box::new(File::create(f).unwrap_or_else(|e| fail(&format!("cannot create {f}: {e}"))))
        }
        None => Box::new(io::stdout()),
    };
    let as_fasta = format == Some(Format::Fasta);
    let mut out = BufWriter::new(fout);

    // the records in chunks, up to an error; nothing is read after it.
    // vsearch reads, and checks, every abundance
    let mut records = reader.with_abundance();
    // each chunk masked, in a worker's own buffer, and written out as bytes
    let mask = |seq: &mut Vec<u8>, Chunk { records, error }: Chunk| -> (Vec<u8>, Option<String>) {
        let mut bytes = Vec::new();
        let mut writer = Writer::new(&mut bytes, as_fasta, 0);
        for (record, _) in &records {
            seq.clear();
            seq.extend_from_slice(record.seq());
            masking.apply(seq);
            writer
                .write(record.header(), None, seq, record.qual())
                .expect("writing to memory");
        }
        writer.flush().expect("writing to memory");
        drop(writer);
        (bytes, error)
    };
    let threads = threads(&matches);
    let workers = Workers::new(threads, Vec::new);
    workers.stream(
        threads,
        || records.chunk(CHUNK),
        mask,
        |(bytes, error)| {
            out.write_all(&bytes)
                .unwrap_or_else(|e| fail(&format!("cannot write: {e}")));
            if let Some(message) = error {
                // the reads before an error are written
                out.flush().unwrap();
                fail(&message);
            }
        },
    );

    out.flush()
        .unwrap_or_else(|e| fail(&format!("cannot write: {e}")));
    if let Some(warning) = reader.stripped_warning() {
        warn(&warning);
    }
}
