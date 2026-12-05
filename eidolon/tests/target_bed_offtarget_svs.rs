//! Under a `target_bed`, an SV event that is not wholly inside the targets gets no reads: no
//! junction reads, no depth change, no duplication extra copy. It stays in the truth VCF, and the
//! log carries one warning with the count so a user can confirm (#891).
//!
//! Falsified when an event outside every target, or straddling a target's edge, still emits
//! `EIDOLON_chimeric_` reads or changes the depth inside the target; when an event wholly inside
//! a target stops emitting; when the warning is missing, repeated, or fires with nothing to warn
//! about; or when the same events without a `target_bed` stop emitting everywhere.

mod common;

use common::{eidolon, read_gzip_fastq_lines};
use std::path::Path;

const CONTIG: &str = "synth1";
const CONTIG_LEN: usize = 1_000_000;
const TARGET: (usize, usize) = (100_000, 180_000);

fn synthetic_sequence(n: usize) -> String {
    let mut x: u64 = 0x1357_9BDF_2468_ACE0;
    (0..n)
        .map(|_| {
            x = x
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ['A', 'C', 'G', 'T'][((x >> 33) & 3) as usize]
        })
        .collect()
}

struct Out {
    names: Vec<String>,
    log: String,
}

impl Out {
    fn chimeric(&self, needle: &str) -> usize {
        self.names
            .iter()
            .filter(|n| n.contains("EIDOLON_chimeric_") && n.contains(needle))
            .count()
    }

    /// Regular reads whose span covers `pos` (names carry `<start>_<end>`).
    fn covering(&self, pos: usize) -> usize {
        self.names
            .iter()
            .filter(|n| n.contains("EIDOLON_generated_"))
            .filter_map(|n| {
                let p: Vec<&str> = n
                    .trim_start_matches('@')
                    .split('/')
                    .next()?
                    .split('_')
                    .collect();
                let k = p.len();
                Some((
                    p[k - 3].parse::<usize>().ok()?,
                    p[k - 2].parse::<usize>().ok()?,
                ))
            })
            .filter(|&(s, e)| s <= pos && pos < e)
            .count()
    }

    fn warnings(&self) -> usize {
        self.log
            .lines()
            .filter(|l| {
                l.contains("structural variant record(s) are not wholly inside the targets")
            })
            .count()
    }
}

fn run(dir: &Path, name: &str, target_bed: bool, records: &[String]) -> Out {
    let out = dir.join(name);
    std::fs::create_dir_all(&out).unwrap();
    let mut fa = format!(">{CONTIG}\n");
    for chunk in synthetic_sequence(CONTIG_LEN).as_bytes().chunks(60) {
        fa.push_str(std::str::from_utf8(chunk).unwrap());
        fa.push('\n');
    }
    std::fs::write(out.join("ref.fa"), fa).unwrap();
    std::fs::write(
        out.join("t.bed"),
        format!("{CONTIG}\t{}\t{}\n", TARGET.0, TARGET.1),
    )
    .unwrap();
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n##contig=<ID={CONTIG},length={CONTIG_LEN}>\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"x\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=MATEID,Number=.,Type=String,Description=\"x\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
    );
    for r in records {
        vcf.push_str(r);
        vcf.push('\n');
    }
    std::fs::write(out.join("in.vcf"), vcf).unwrap();
    let bed = if target_bed {
        format!("target_bed: {}\n", out.join("t.bed").display())
    } else {
        String::new()
    };
    std::fs::write(
        out.join("c.yml"),
        format!(
            "reference: {d}/ref.fa\n{bed}input_vcf: {d}/in.vcf\nread_len: 100\ncoverage: 30\n\
             ploidy: 2\npaired_ended: true\nfragment_mean: 250\nfragment_st_dev: 25\n\
             produce_vcf: false\nproduce_fastq: true\nproduce_bam: false\nshuffle_fastq: false\n\
             sv_rate_scale: 0.0\noverwrite_output: true\noutput_dir: {d}\noutput_basename: o\n\
             rng_seed: offtarget\nnum_threads: 4\n",
            d = out.display()
        ),
    )
    .unwrap();
    let output = eidolon()
        .args(["gen-reads", "-c"])
        .arg(out.join("c.yml"))
        .output()
        .unwrap();
    assert!(output.status.success(), "gen-reads failed");
    let names = read_gzip_fastq_lines(&out.join("o_r1.fastq.gz"))
        .into_iter()
        .step_by(4)
        .collect();
    Out {
        names,
        log: String::from_utf8_lossy(&output.stdout).into_owned(),
    }
}

fn sv(pos: usize, id: &str, kind: &str, end: usize) -> String {
    let len = if kind == "DEL" {
        -((end - pos) as i64)
    } else {
        (end - pos) as i64
    };
    format!(
        "{CONTIG}\t{pos}\t{id}\tN\t<{kind}>\t60\tPASS\tSVTYPE={kind};END={end};SVLEN={len}\tGT\t0|1"
    )
}

/// One event wholly inside the target, and one of each type outside or straddling it.
fn events() -> Vec<String> {
    vec![
        sv(120_000, "in_del", "DEL", 121_000),
        sv(500_000, "out_del", "DEL", 501_000),
        sv(520_000, "out_inv", "INV", 521_000),
        sv(540_000, "out_dup", "DUP", 543_000),
        sv(179_500, "edge_del", "DEL", 181_000),
        // A breakend pair with both ends outside the target.
        format!(
            "{CONTIG}\t560000\tb_a\tG\tG]{CONTIG}:600000]\t60\tPASS\tSVTYPE=BND;MATEID=b_b\tGT\t0|1"
        ),
        format!(
            "{CONTIG}\t600000\tb_b\tC\tC]{CONTIG}:560000]\t60\tPASS\tSVTYPE=BND;MATEID=b_a\tGT\t0|1"
        ),
    ]
}

#[test]
fn events_not_wholly_on_target_get_no_reads_and_one_warning() {
    let tmp = tempfile::tempdir().unwrap();
    let o = run(tmp.path(), "targeted", true, &events());
    let inside = o.chimeric("_120000_121000");
    assert!(
        inside > 10,
        "the on-target deletion emitted {inside} junction reads"
    );
    for (what, needle) in [
        ("outside DEL", "_500000_501000"),
        ("outside INV", "_520000_521000"),
        ("outside DUP", "_540000_543000"),
        ("edge-straddling DEL", "_179500_181000"),
        (
            "breakend with both ends off target",
            "EIDOLON_chimeric_synth1_",
        ),
    ] {
        assert_eq!(o.chimeric(needle), 0, "{what} still emitted junction reads");
    }
    assert_eq!(o.warnings(), 1, "expected one warning, log:\n{}", o.log);
    assert!(
        o.log.contains("5 structural variant record(s)")
            || o.log.contains("6 structural variant record(s)"),
        "the warning should carry the count, log:\n{}",
        o.log
    );
}

#[test]
fn an_event_straddling_a_target_edge_does_not_change_depth_inside_it() {
    let tmp = tempfile::tempdir().unwrap();
    let edge = vec![sv(179_500, "edge_del", "DEL", 181_000)];
    let with = run(tmp.path(), "edge", true, &edge);
    let control = run(tmp.path(), "edge_ctrl", true, &[]);
    let (mut a, mut b) = (0usize, 0usize);
    for pos in (179_550..179_950).step_by(25) {
        a += with.covering(pos);
        b += control.covering(pos);
    }
    assert!(
        b > 200,
        "control covers only {b} read-positions; too few to compare"
    );
    assert!(
        (a as f64) > 0.95 * (b as f64),
        "depth under the straddling deletion fell to {a} from {b}"
    );
}

#[test]
fn no_warning_when_every_event_is_on_target() {
    let tmp = tempfile::tempdir().unwrap();
    let o = run(
        tmp.path(),
        "all_in",
        true,
        &[sv(120_000, "in_del", "DEL", 121_000)],
    );
    assert_eq!(
        o.warnings(),
        0,
        "a warning with nothing to warn about:\n{}",
        o.log
    );
    assert!(o.chimeric("_120000_121000") > 10);
}

#[test]
fn without_a_target_bed_the_same_events_emit_everywhere() {
    let tmp = tempfile::tempdir().unwrap();
    let o = run(tmp.path(), "no_bed", false, &events());
    for needle in [
        "_120000_121000",
        "_500000_501000",
        "_520000_521000",
        "_540000_543000",
    ] {
        assert!(
            o.chimeric(needle) > 0,
            "{needle} emitted nothing without a target_bed"
        );
    }
    assert_eq!(o.warnings(), 0);
}

fn bnd_pair(a: usize, b: usize, id: &str) -> Vec<String> {
    vec![
        format!(
            "{CONTIG}\t{a}\t{id}a\tG\tG]{CONTIG}:{b}]\t60\tPASS\tSVTYPE=BND;MATEID={id}b\tGT\t0|1"
        ),
        format!(
            "{CONTIG}\t{b}\t{id}b\tC\tC]{CONTIG}:{a}]\t60\tPASS\tSVTYPE=BND;MATEID={id}a\tGT\t0|1"
        ),
    ]
}

/// A breakend's reads are named `EIDOLON_chimeric_<contig>_<pos>_<contig>_<mate>_...`.
#[test]
fn a_breakend_is_simulated_if_either_end_is_on_target_and_not_if_neither_is() {
    let tmp = tempfile::tempdir().unwrap();
    let tag = format!("EIDOLON_chimeric_{CONTIG}_");
    let on = run(
        tmp.path(),
        "bnd_on",
        true,
        &bnd_pair(130_000, 150_000, "on"),
    );
    assert!(
        on.chimeric(&tag) > 10,
        "a breakend wholly on target emitted {} reads, so the check below tests nothing",
        on.chimeric(&tag)
    );
    assert_eq!(on.warnings(), 0);
    // One end on target: the junction is still captured, once (the pair is deduplicated).
    let half = run(
        tmp.path(),
        "bnd_half",
        true,
        &bnd_pair(150_000, 600_000, "half"),
    );
    let untargeted = run(
        tmp.path(),
        "bnd_half_all",
        false,
        &bnd_pair(150_000, 600_000, "half"),
    );
    assert!(
        half.chimeric(&tag) > 10,
        "a breakend with one end on target emitted {} reads",
        half.chimeric(&tag)
    );
    assert_eq!(
        half.chimeric(&tag),
        untargeted.chimeric(&tag),
        "one end on target should emit the same junction count as an untargeted run"
    );
    assert_eq!(half.warnings(), 0);
    // Neither end on target: nothing.
    let off = run(
        tmp.path(),
        "bnd_off",
        true,
        &bnd_pair(500_000, 600_000, "off"),
    );
    assert_eq!(
        off.chimeric(&tag),
        0,
        "a breakend with neither end on target emitted reads"
    );
    assert_eq!(off.warnings(), 1);
}

/// Fragments that cross a duplication's start are diverted from the regular pass to be replaced by
/// the chimeric pass. With the event left out of the reads, nothing may be diverted either.
#[test]
fn a_duplication_straddling_a_target_edge_does_not_divert_fragments_inside_it() {
    let tmp = tempfile::tempdir().unwrap();
    let dup = vec![sv(179_950, "edge_dup", "DUP", 180_050)];
    let with = run(tmp.path(), "dup_edge", true, &dup);
    let control = run(tmp.path(), "dup_edge_ctrl", true, &[]);
    let (mut a, mut b) = (0usize, 0usize);
    for pos in (179_700..179_950).step_by(10) {
        a += with.covering(pos);
        b += control.covering(pos);
    }
    assert!(
        b > 200,
        "control covers only {b} read-positions; too few to compare"
    );
    assert!(
        (a as f64) > 0.95 * (b as f64),
        "depth ahead of the straddling duplication fell to {a} from {b}"
    );
}
