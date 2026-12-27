#![forbid(unsafe_code)]

//! Measure fresh compilations of one consumer against a prebuilt library.
//! Pass the rustc executable and the default-feature la-stack rlib paths.

use std::env;
use std::io::{self, Write};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

fn measure(command: &mut Command) -> io::Result<Duration> {
    let start = Instant::now();
    let status = command.status()?;
    let elapsed = start.elapsed();
    if !status.success() {
        return Err(io::Error::other(format!("compiler failed with {status}")));
    }
    Ok(elapsed)
}

fn main() -> io::Result<()> {
    let mut args = env::args_os().skip(1);
    let invalid = || io::Error::new(io::ErrorKind::InvalidInput, "expected rustc and rlib paths");
    let rustc = args.next().ok_or_else(invalid)?;
    let mut library = std::ffi::OsString::from("la_stack=");
    library.push(args.next().ok_or_else(invalid)?);
    if args.next().is_some() {
        return Err(invalid());
    }
    let mut output = io::stdout().lock();
    writeln!(output, "dimension,pair,first,literal_ns,solve_ns")?;
    for d in 2..=5 {
        let compiler = |mode: &str| {
            let mut cmd = Command::new(&rustc);
            cmd.args([
                "--edition=2024",
                "--crate-type=lib",
                "-Dwarnings",
                "-O",
                "--emit=obj",
                "-o",
                "-",
            ])
            .args(["--cfg", mode, "--extern"])
            .arg(&library)
            .arg(concat!(env!("CARGO_MANIFEST_DIR"), "/compile_probe.rs"))
            .env("SOLVE_DIM", d.to_string())
            .stdout(Stdio::null());
            cmd
        };
        let mut literal = compiler("literal");
        let mut solve = compiler(r#"feature="bench""#);
        // Warm both paths and alternate order to limit drift between pairs.
        measure(&mut literal)?;
        measure(&mut solve)?;
        for pair in 1..=40 {
            let (first, control, candidate) = if pair % 2 == 0 {
                let elapsed = measure(&mut solve)?;
                ("solve", measure(&mut literal)?, elapsed)
            } else {
                ("literal", measure(&mut literal)?, measure(&mut solve)?)
            };
            writeln!(
                output,
                "{d},{pair},{first},{},{}",
                control.as_nanos(),
                candidate.as_nanos()
            )?;
        }
    }
    output.flush()
}
