# vim: ft=snakemake

############################################
# User-defined parameters
############################################

# SINGLEPLEX REQUIRED: user must fill these for singleplex, ignored if not multiplex
TARGETS = ['gblocks']
CROSS   = []

# shared option for multiplex and singleplex
HOST    = []

# MULTIPLEX REQUIRED: Multiplex targets, will be ignored if not multiplex
PANEL = []

# Derived sets
OFF_TARGETS = CROSS + HOST
ALL_TARGETS = list(set(TARGETS + OFF_TARGETS))

# Safe first-target reference for evaluate rules (avoids IndexError when TARGETS is empty)
PRIMARY_TARGET = TARGETS[0] if TARGETS else ""

# Directories
TARGET_DIR = "target_seqs/original"

# Parameter file
PARAMS = "params.txt"

# Run ID for unique output directories (set automatically or override)
RUN_ID = "20260610_212645"

# Pipeline Design Options
MULTIPLEX = bool(int(config.get("multiplex", 0)))

############################################
# Template safety checks (fail fast)
############################################

if not TARGETS and not MULTIPLEX:
    raise ValueError(
        "TARGETS is empty. Please define TARGETS in the Snakefile."
    )

############################################
# Snakemake setup
############################################

MAX_CORES = workflow.cores or 1

import os
import sys
from datetime import datetime
from pathlib import Path
import shlex
import shutil

############################################
# Normalize FASTA file extensions
############################################

# Accept .fa, .fasta, .fna — rename non-.fa to .fa
ALLOWED_FASTA_EXT = {'.fa', '.fasta', '.fna'}

if os.path.isdir(TARGET_DIR):
    for _fname in os.listdir(TARGET_DIR):
        _fpath = os.path.join(TARGET_DIR, _fname)
        if not os.path.isfile(_fpath):
            continue
        _base, _ext = os.path.splitext(_fname)
        if _ext.lower() in ('.fasta', '.fna'):
            _new_path = os.path.join(TARGET_DIR, _base + '.fa')
            if os.path.exists(_new_path):
                raise ValueError(
                    f"Cannot rename '{_fpath}' to '{_new_path}': "
                    f"a .fa file with that name already exists"
                )
            os.rename(_fpath, _new_path)

# Generate RUN_ID if not set
_auto_id = not RUN_ID
if _auto_id:
    RUN_ID = datetime.now().strftime("%Y%m%d_%H%M%S")

# Avoid overwriting existing runs: only when auto-generated
# (Snakemake subprocess workers re-parse this file, so a hardcoded
#  RUN_ID must stay stable even after the directory is created.)
if _auto_id:
    _base_id = RUN_ID
    _suffix = 2
    while os.path.exists(f"runs/{RUN_ID}"):
        RUN_ID = f"{_base_id}_{_suffix}"
        _suffix += 1

RUN_DIR = f"runs/{RUN_ID}"

# Rule priority: resolve ambiguities from flat directory structure.
# prepare_pset_fasta has a greedy {filename} wildcard; quick_design and
# generate_primers both produce _init.fa/_init.feat (checkpoint picks one).
ruleorder: quick_design_on_target > generate_primers > prepare_pset_fasta
ruleorder: quick_design_on_target > evaluate
ruleorder: quick_design_on_target > prepare_features
ruleorder: generate_primers > prepare_features
ruleorder: filter_primer_list > prepare_pset_fasta
ruleorder: generate_probes > prepare_pset_fasta
ruleorder: resolve_target_seq > prepare_pset_fasta
ruleorder: filter_primer_list > extract_probe_from_pset > prepare_pset_fasta
ruleorder: quick_design_on_target > parse_probe_mapping

# Probe mode
PROBE_MODE = bool(int(config.get("probe", 0)))

# Create wildcard pattern for targets
if MULTIPLEX:
    TARGETS_PATTERN = "|".join(PANEL) if PANEL else ".*"
    ALL_TARGETS_PATTERN = "|".join(set(PANEL + HOST)) if (PANEL or HOST) else ".*"
else:
    TARGETS_PATTERN = "|".join(TARGETS) if TARGETS else ".*"
    ALL_TARGETS_PATTERN = "|".join(ALL_TARGETS) if ALL_TARGETS else ".*"

# Read integer params from the params file (probe filtering, alignment seed length)
def _read_int_param(name, default):
    """Read an integer parameter from params file."""
    if not os.path.exists(PARAMS):
        return default
    with open(PARAMS) as f:
        for line in f:
            if line.strip().startswith(name):
                try:
                    return int(line.split('=')[1].strip().split('#')[0].strip())
                except:
                    return default
    return default

PROBE_MAX_MISMATCHES = _read_int_param('PROBE_MAX_MISMATCHES', 2)
PROBE_MAX_INDELS = _read_int_param('PROBE_MAX_INDELS', 0)

# bowtie2 seed length (-L). 6 is tuned for viral genomes of tens of kilobases.
# Against a reference of tens of megabases the seed search becomes intractable
# (135 s for five primers on 72 Mb), so a longer seed is chosen for those.
# Setting SEED_LEN in params.txt overrides the choice for every reference.
SEED_LEN = _read_int_param('SEED_LEN', 0)  # 0 = choose from the reference size
SEED_LEN_LARGE_REF_BYTES = 10_000_000

def seed_len(target):
    """bowtie2 -L for this reference: 10 over SEED_LEN_LARGE_REF_BYTES, else 6."""
    if SEED_LEN:
        return SEED_LEN
    try:
        big = os.path.getsize(f"{TARGET_DIR}/{target}.fa") > SEED_LEN_LARGE_REF_BYTES
    except OSError:
        return 6
    return 10 if big else 6

############################################
# Helper functions
############################################

def count_seqs(target):
    path = f"{TARGET_DIR}/{target}.fa"
    if not os.path.exists(path):
        raise FileNotFoundError(f"Missing FASTA file: {path}")
    with open(path) as f:
        return sum(1 for l in f if l.startswith(">"))

# grabs all other sequences in PANEL except for current target
def off_targets(on):
    return [t for t in PANEL if t != on]

def check_ids(fasta):
    """Validate primer pairs in FASTA file."""
    seen = {}

    with open(fasta) as f:
        for line in f:
            if not line.startswith(">"):
                continue

            name = line[1:].strip()
            if name.endswith("_for"):
                seen.setdefault(name[:-4], set()).add("for")
            elif name.endswith("_rev"):
                seen.setdefault(name[:-4], set()).add("rev")
            elif name.endswith("_pro"):
                seen.setdefault(name[:-4], set()).add("pro")

    ids = sorted(pid for pid, tags in seen.items() if {"for", "rev"} <= tags)

    if not ids:
        raise ValueError(
            f"No valid primer pairs found in {fasta} "
            "(expected *_for and *_rev entries)."
        )

    print(f"{len(ids)} primer set(s) will be evaluated from {fasta}")

    return ids


def has_probe(fasta):
    """Check if FASTA file contains probe entries (*_pro)."""
    with open(fasta) as f:
        for line in f:
            if line.startswith(">") and line.strip().endswith("_pro"):
                return True
    return False

############################################
# Evaluate mode configuration
############################################

EVALUATE = bool(int(config.get("evaluate", 0)))
FOR  = config.get("for")
REV  = config.get("rev")
PRO  = config.get("pro")
PSET = config.get("pset")

if EVALUATE:
    direct_ok = FOR is not None and REV is not None
    pset_ok   = PSET is not None

    if direct_ok and pset_ok:
        raise ValueError("Use either (for, rev) OR pset, not both")

    if not direct_ok and not pset_ok:
        raise ValueError("Evaluate mode requires either (for, rev) or pset")

    if pset_ok:
        PSET_PATH = Path(PSET)
        if not PSET_PATH.exists():
            raise FileNotFoundError(f"PSET not found: {PSET_PATH}")

        PSET_NAME = PSET_PATH.stem
    else:
        # Build a readable name from primer sequences
        f_tag = (FOR[:5] + FOR[-5:]).upper() if len(FOR) >= 10 else FOR.upper()
        r_tag = (REV[:5] + REV[-5:]).upper() if len(REV) >= 10 else REV.upper()
        PSET_NAME = f"eval_f_{f_tag}_r_{r_tag}"

############################################
# Route targets: quick vs standard (computed at parse time)
############################################

# Quick mode: multi-sequence targets in design mode (including probe mode)
# Standard mode: single-sequence targets or evaluate mode
if not EVALUATE:
    QUICK_TARGETS = [t for t in TARGETS if count_seqs(t) > 1]
    STANDARD_TARGETS = [t for t in TARGETS if count_seqs(t) <= 1]
else:
    QUICK_TARGETS = []
    STANDARD_TARGETS = list(TARGETS)

QUICK_PATTERN = "|".join(QUICK_TARGETS) if QUICK_TARGETS else "NEVER_MATCH_QD"
STANDARD_PATTERN = "|".join(STANDARD_TARGETS) if STANDARD_TARGETS else "NEVER_MATCH_SD"
QUICK_SET = set(QUICK_TARGETS)

def _eval_path(virus):
    """Return eval file path inside _{virus}/ subdir."""
    return f"{RUN_DIR}/_{virus}/{virus}.{virus}.eval"

def _select_init_feat(wc):
    """Select init features file."""
    if EVALUATE:
        return f"{RUN_DIR}/{wc.virus}.feat"
    return f"{RUN_DIR}/{wc.virus}_init.feat"

def _select_prev_eval(wc):
    """Select previous eval file for off-target prepare_input."""
    if wc.virus == wc.target or EVALUATE:
        return []
    return [_eval_path(wc.virus)]

############################################
# Final targets
############################################

if EVALUATE:
    rule all:
        input:
            f"{RUN_DIR}/_{PRIMARY_TARGET}/{PSET_NAME}.{PRIMARY_TARGET}.eval.rescue_done"

elif MULTIPLEX:
    MULTIPLEX_STEM = "_".join(sorted(PANEL))

    rule all:
        input:
            f"{RUN_DIR}/{MULTIPLEX_STEM}_final.csv"

    rule select_best_multiplex:
        input:
            csvs=expand(f"{RUN_DIR}/{{on}}_final.csv", on=PANEL)
        output:
            f"{RUN_DIR}/{MULTIPLEX_STEM}_final.csv"
        params:
            params_arg=f"--params '{PARAMS}'" if PROBE_MODE else ""
        shell:
            "primercast select-multiplex "
            "{input.csvs} "
            "--out '{output}' {params.params_arg}"

    rule build_final_output:
        wildcard_constraints:
            on=TARGETS_PATTERN
        input:
            eval_on=lambda wc: _eval_path(wc.on),
            eval_off=lambda wc: [f"{RUN_DIR}/_{t}/{wc.on}.{t}.eval" for t in off_targets(wc.on)],
            fa=f"{RUN_DIR}/{{on}}_filt.fa",
            ref="target_seqs/original/{on}.fa",
            probe_mapping_on=lambda wc: (
                f"{RUN_DIR}/_{wc.on}/{wc.on}.{wc.on}.probe.csv" if PROBE_MODE else []
            ),
            probe_mapping_off=lambda wc: (
                [f"{RUN_DIR}/_{t}/{wc.on}.{t}.probe.csv" for t in off_targets(wc.on)]
                if PROBE_MODE else []
            ),
            probe_seqs=lambda wc: (
                f"{RUN_DIR}/{wc.on}_filt_probes.fa" if PROBE_MODE else []
            )
        output:
            f"{RUN_DIR}/{{on}}_final.csv"
        params:
            off_arg=lambda wc, input: "--off " + " ".join(shlex.quote(str(f)) for f in input.eval_off) if input.eval_off else "",
            probe_args=lambda wc, input: (
                f"--probe-mapping-on {shlex.quote(str(input.probe_mapping_on))} "
                f"--probe-mapping-off {' '.join(shlex.quote(str(f)) for f in input.probe_mapping_off)} "
                f"--probe-seqs {shlex.quote(str(input.probe_seqs))}"
                if PROBE_MODE else ""
            )
        shell:
            "primercast build-output "
            "--on '{input.eval_on}' {params.off_arg} "
            "--fa '{input.fa}' --out '{output}' --name '{wildcards.on}' "
            "--params '{PARAMS}' --ref '{input.ref}' {params.probe_args}"


else:
    rule all:
        input:
            expand(f"{RUN_DIR}/{{virus}}_final.csv", virus=TARGETS)

    rule build_final_output:
        wildcard_constraints:
            virus=TARGETS_PATTERN
        input:
            eval_on=lambda wc: _eval_path(wc.virus),
            eval_off=lambda wc: [f"{RUN_DIR}/_{t}/{wc.virus}.{t}.eval" for t in OFF_TARGETS],
            fa=f"{RUN_DIR}/{{virus}}_filt.fa",
            ref="target_seqs/original/{virus}.fa",
            probe_mapping_on=lambda wc: (
                f"{RUN_DIR}/_{wc.virus}/{wc.virus}.{wc.virus}.probe.csv" if PROBE_MODE else []
            ),
            probe_mapping_off=lambda wc: (
                [f"{RUN_DIR}/_{t}/{wc.virus}.{t}.probe.csv" for t in OFF_TARGETS]
                if PROBE_MODE else []
            ),
            probe_seqs=lambda wc: (
                f"{RUN_DIR}/{wc.virus}_filt_probes.fa" if PROBE_MODE else []
            )
        output:
            f"{RUN_DIR}/{{virus}}_final.csv"
        params:
            off_arg=lambda wc, input: "--off " + " ".join(shlex.quote(str(f)) for f in input.eval_off) if input.eval_off else "",
            probe_args=lambda wc, input: (
                f"--probe-mapping-on {shlex.quote(str(input.probe_mapping_on))} "
                f"--probe-mapping-off {' '.join(shlex.quote(str(f)) for f in input.probe_mapping_off)} "
                f"--probe-seqs {shlex.quote(str(input.probe_seqs))}"
                if PROBE_MODE else ""
            )
        shell:
            "primercast build-output "
            "--on '{input.eval_on}' {params.off_arg} "
            "--fa '{input.fa}' --out '{output}' --name '{wildcards.virus}' "
            "--params '{PARAMS}' --ref '{input.ref}' {params.probe_args}"


############################################
# MSA
############################################


rule make_MSA:
    wildcard_constraints:
        virus=TARGETS_PATTERN
    input:
        "target_seqs/original/{virus}.fa"
    output:
        "target_seqs/msa/{virus}.aln"
    threads:
        min(8, MAX_CORES)
    shell:
        "mafft --retree 1 --6merpair --thread {threads} '{input}' > '{output}' 2>/dev/null"


rule resolve_target_seq:
    wildcard_constraints:
        virus=STANDARD_PATTERN
    input:
        src="target_seqs/original/{virus}.fa"
    output:
        f"{RUN_DIR}/{{virus}}_selected.fa"
    run:
        os.makedirs(os.path.dirname(output[0]), exist_ok=True)
        shell("cp '{input.src}' '{output}'")

############################################
# Primer generation
############################################

rule generate_primers:
    wildcard_constraints:
        virus=STANDARD_PATTERN
    input:
        f"{RUN_DIR}/{{virus}}_selected.fa"
    output:
        fasta=f"{RUN_DIR}/{{virus}}_init.fa",
        features=f"{RUN_DIR}/{{virus}}_init.feat"
    shell:
        "primercast generate "
        "--in '{input}' --out '{output.fasta}' "
        "--params '{PARAMS}' --name '{wildcards.virus}'"


rule generate_probes:
    """Generate probe candidates from target sequences."""
    wildcard_constraints:
        virus=STANDARD_PATTERN
    input:
        seqs=f"{RUN_DIR}/{{virus}}_selected.fa"
    output:
        fasta=f"{RUN_DIR}/{{virus}}_probe.fa",
        features=f"{RUN_DIR}/{{virus}}_probe.feat"
    shell:
        "primercast generate-probe "
        "--in '{input.seqs}' --out '{output.fasta}' "
        "--params '{PARAMS}' --name '{wildcards.virus}'"


############################################
# Quick design mode (multi-sequence targets)
############################################

if PROBE_MODE:
    rule quick_design_on_target:
        """Run quick-design with probe-first mode for on-target sensitivity."""
        wildcard_constraints:
            virus=QUICK_PATTERN
        input:
            target="target_seqs/original/{virus}.fa",
            msa="target_seqs/msa/{virus}.aln"
        output:
            eval=f"{RUN_DIR}/_{{virus}}/{{virus}}.{{virus}}.eval",
            fasta=f"{RUN_DIR}/{{virus}}_init.fa",
            features=f"{RUN_DIR}/{{virus}}_init.feat",
            probe_fa=f"{RUN_DIR}/{{virus}}_probe.fa",
            probe_feat=f"{RUN_DIR}/{{virus}}_probe.feat",
            probe_csv=f"{RUN_DIR}/_{{virus}}/{{virus}}.{{virus}}.probe.csv",
            probe_pair_csv=f"{RUN_DIR}/_{{virus}}/{{virus}}.{{virus}}.probe_pair_assignments.csv"
        threads:
            min(4, MAX_CORES)
        shell:
            "primercast quick-design "
            "--target '{input.target}' --msa '{input.msa}' "
            "--out '{output.eval}' "
            "--init-fa '{output.fasta}' --init-feat '{output.features}' "
            "--probe-mode --probe-fa '{output.probe_fa}' --probe-feat '{output.probe_feat}' "
            "--probe-csv '{output.probe_csv}' "
            "--probe-pair-csv '{output.probe_pair_csv}' "
            "--params '{PARAMS}' --name '{wildcards.virus}' "
            "--threads {threads}"
else:
    rule quick_design_on_target:
        """Run quick-design for on-target sensitivity when n > 1 sequences."""
        wildcard_constraints:
            virus=QUICK_PATTERN
        input:
            target="target_seqs/original/{virus}.fa",
            msa="target_seqs/msa/{virus}.aln"
        output:
            eval=f"{RUN_DIR}/_{{virus}}/{{virus}}.{{virus}}.eval",
            fasta=f"{RUN_DIR}/{{virus}}_init.fa",
            features=f"{RUN_DIR}/{{virus}}_init.feat"
        threads:
            min(4, MAX_CORES)
        shell:
            "primercast quick-design "
            "--target '{input.target}' --msa '{input.msa}' "
            "--out '{output.eval}' "
            "--init-fa '{output.fasta}' --init-feat '{output.features}' "
            "--params '{PARAMS}' --name '{wildcards.virus}' "
            "--threads {threads}"


############################################
# Evaluation of user-defined primers
############################################

rule prepare_pset_fasta:
    wildcard_constraints:
        filename="[^./]+"
    output:
        fasta=f"{RUN_DIR}/{{filename}}.fa"
    run:
        out = Path(output.fasta)
        out.parent.mkdir(parents=True, exist_ok=True)

        # case 1: pset provided → copy
        if config.get("pset"):
            src = Path(config["pset"])
            shutil.copyfile(src, out)

        # case 2: direct for / rev → generate
        # Store the reverse primer as-is (5'→3').  The user supplies it in
        # the same convention the 'generate' command produces: tiled from
        # the RC strand, so bowtie2 will align it with orientation 16,
        # which is what prepare_input expects for reverse primers.
        else:
            for_seq = config["for"]
            rev_seq = config["rev"]

            # Use a readable primer pair ID from the sequences
            f_tag = (for_seq[:5] + for_seq[-5:]).upper() if len(for_seq) >= 10 else for_seq.upper()
            r_tag = (rev_seq[:5] + rev_seq[-5:]).upper() if len(rev_seq) >= 10 else rev_seq.upper()
            pair_id = f"f_{f_tag}_r_{r_tag}"

            with open(out, "w") as f:
                f.write(f">{pair_id}_for\n{for_seq}\n>{pair_id}_rev\n{rev_seq}\n")
                # Optionally add probe sequence
                pro_seq = config.get("pro")
                if pro_seq:
                    f.write(f">{pair_id}_pro\n{pro_seq}\n")

        ids = check_ids(out)

rule prepare_features:
    wildcard_constraints:
        filename="[^./]+"
    input:
        fa=f"{RUN_DIR}/{{filename}}.fa"
    output:
        feat=f"{RUN_DIR}/{{filename}}.feat"
    shell:
        "primercast prepare-features "
        "--fa '{input.fa}' "
        "--out '{output.feat}'"

rule extract_probe_from_pset:
    """Extract probe entries (*_pro) from evaluate FASTA into separate file."""
    wildcard_constraints:
        filename="[^./]+"
    input:
        fasta=f"{RUN_DIR}/{{filename}}.fa"
    output:
        probe_fa=f"{RUN_DIR}/{{filename}}_probes.fa"
    run:
        from Bio import SeqIO
        probes = [r for r in SeqIO.parse(input.fasta, "fasta") if r.id.endswith("_pro")]
        with open(output.probe_fa, "w") as f:
            SeqIO.write(probes, f, "fasta")
        print(f"Extracted {len(probes)} probe(s) to {output.probe_fa}")


# Determine if probe evaluation is needed at DAG time:
# - Direct input (--for/--rev/--pro): check PRO config
# - PSET file: check the file for _pro entries (file exists at DAG time)
if EVALUATE:
    EVAL_HAS_PROBE = PRO is not None if not PSET else has_probe(str(PSET_PATH))
else:
    EVAL_HAS_PROBE = False

rule evaluate_pset:
    wildcard_constraints:
        filename="[^./]+"
    input:
        eval_on=f"{RUN_DIR}/_{PRIMARY_TARGET}/{{filename}}.{PRIMARY_TARGET}.eval",
        eval_off=lambda wc: [f"{RUN_DIR}/_{t}/{wc.filename}.{t}.eval" for t in OFF_TARGETS],
        fasta=f"{RUN_DIR}/{{filename}}.fa",
        off_refs=lambda wc: [f"target_seqs/original/{t}.fa" for t in OFF_TARGETS],
        probe_csv_on=lambda wc: (
            f"{RUN_DIR}/_{PRIMARY_TARGET}/{wc.filename}.{PRIMARY_TARGET}.probe.csv"
            if EVAL_HAS_PROBE else []
        ),
        probe_csv_off=lambda wc: (
            [f"{RUN_DIR}/_{t}/{wc.filename}.{t}.probe.csv" for t in OFF_TARGETS]
            if EVAL_HAS_PROBE else []
        ),
        probe_fa=lambda wc: (
            f"{RUN_DIR}/{wc.filename}_probes.fa"
            if EVAL_HAS_PROBE else []
        )
    output:
        directory(f"{RUN_DIR}/{{filename}}")
    params:
        ids=lambda wc: " ".join(shlex.quote(i) for i in check_ids(f"{RUN_DIR}/{wc.filename}.fa")),
        off_arg=lambda wc, input: "--off " + " ".join(shlex.quote(str(f)) for f in input.eval_off) if input.eval_off else "",
        off_ref_arg=lambda wc, input: "--off-ref " + " ".join(shlex.quote(str(f)) for f in input.off_refs) if input.off_refs else "",
        probe_args=lambda wc, input: (
            f"--probe-mapping-on {shlex.quote(str(input.probe_csv_on))} "
            f"--probe-mapping-off {' '.join(shlex.quote(str(f)) for f in input.probe_csv_off)} "
            f"--probe-seqs {shlex.quote(str(input.probe_fa))} "
            f"--probe-max-mismatches {PROBE_MAX_MISMATCHES} "
            f"--probe-max-indels {PROBE_MAX_INDELS}"
            if EVAL_HAS_PROBE else ""
        )
    shell:
        "primercast export-report "
        "--on '{input.eval_on}' "
        "{params.off_arg} "
        "{params.off_ref_arg} "
        "--out '{output}' "
        "--names {params.ids} "
        "{params.probe_args} "
        "--primer-fasta '{input.fasta}' "
        f"--ref 'target_seqs/original/{PRIMARY_TARGET}.fa'"


############################################
# Alignment
############################################

rule build_index:
    wildcard_constraints:
        target=ALL_TARGETS_PATTERN
    input:
        "target_seqs/original/{target}.fa"
    output:
        "bt2_index/{target}.1.bt2"
    threads:
        lambda wc: min(4, MAX_CORES) if count_seqs(wc.target) > 1000 else 1
    shell:
        "bowtie2-build --threads {threads} '{input}' 'bt2_index/{wildcards.target}'"


rule align:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        fasta=lambda wc: (
            f"{RUN_DIR}/{wc.virus}.fa" if EVALUATE
            else (f"{RUN_DIR}/{wc.virus}_init.fa"
                    if wc.virus == wc.target
                    else f"{RUN_DIR}/{wc.virus}_filt.fa")
        ),
        index="bt2_index/{target}.1.bt2"
    output:
        temp(f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.sam")
    threads:
        min(2, MAX_CORES)
    params:
        reference=lambda wc: f"bt2_index/{wc.target}",
        mapOption=lambda wc: f"--mp 2,2 --np 2 --rdg 4,4 --rfg 4,4 -L {seed_len(wc.target)} -N 1 --score-min L,-0.6,-0.6"
    shell:
        "bowtie2 -x '{params.reference}' -U '{input.fasta}' -f "
        "-p {threads} -k 50000 {params.mapOption} "
        "--no-hd --no-unal -S '{output}'"


rule align_probes:
    """Align probes to on/off targets (design and evaluate modes)."""
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        fasta=lambda wc: (
            f"{RUN_DIR}/{wc.virus}_probes.fa" if EVALUATE
            else (f"{RUN_DIR}/{wc.virus}_probe.fa"
                    if wc.virus == wc.target
                    else f"{RUN_DIR}/{wc.virus}_filt_probes.fa")
        ),
        index="bt2_index/{target}.1.bt2"
    output:
        temp(f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.probe.sam")
    threads:
        min(2, MAX_CORES)
    params:
        reference=lambda wc: f"bt2_index/{wc.target}",
        mapOption=lambda wc: f"--mp 3,3 --np 2 --rdg 6,4 --rfg 6,4 -L {seed_len(wc.target)} -N 1 --score-min L,-0.6,-0.6"
    shell:
        "bowtie2 -x '{params.reference}' -U '{input.fasta}' -f "
        "-p {threads} -k 50000 {params.mapOption} "
        "--no-hd --no-unal -S '{output}'"


rule parse_probe_mapping:
    """Parse probe SAM file into mapping table (design mode off-target)."""
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        sam=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.probe.sam"
    output:
        f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.probe.csv"
    shell:
        "primercast parse-probe-mapping "
        "--sam '{input.sam}' --out '{output}'"


if EVALUATE:
    ruleorder: evaluate_probe_direct > parse_probe_mapping

    rule evaluate_probe_direct:
        """Wobble-aware probe matching for evaluate mode (replaces bowtie2)."""
        wildcard_constraints:
            virus="[^./]+",
            target=ALL_TARGETS_PATTERN
        input:
            eval_full=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.eval",
            probe_fa=f"{RUN_DIR}/{{virus}}_probes.fa",
            ref="target_seqs/original/{target}.fa"
        output:
            f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.probe.csv"
        params:
            max_mm=PROBE_MAX_MISMATCHES if EVAL_HAS_PROBE else 3,
            max_indels=PROBE_MAX_INDELS if EVAL_HAS_PROBE else 0
        shell:
            "primercast evaluate-probe "
            "--probe-fa '{input.probe_fa}' "
            "--eval-full '{input.eval_full}.full' "
            "--ref '{input.ref}' "
            "--out '{output}' "
            "--max-mismatches {params.max_mm} "
            "--max-indels {params.max_indels}"


############################################
# Mapping post-processing
############################################

rule parse_map:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.sam"
    output:
        temp(f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.parsed")
    shell:
        "sam2pairwise < '{input}' > '{output}'"


rule process_map:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        sam=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.sam",
        parsed=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.parsed"
    output:
        temp(f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.mapped.temp")
    run:
        pseqs = input.parsed + ".pseq"
        tseqs = input.parsed + ".tseq"
        matches = input.parsed + ".match"

        shell(f'awk "NR % 4 == 2" {shlex.quote(input.parsed)} > {shlex.quote(pseqs)}')
        shell(f'awk "NR % 4 == 3" {shlex.quote(input.parsed)} > {shlex.quote(matches)}')
        shell(f'awk "NR % 4 == 0" {shlex.quote(input.parsed)} > {shlex.quote(tseqs)}')
        shell(
            f"cut -f1-4 {shlex.quote(str(input.sam))} | "
            f"paste - {shlex.quote(pseqs)} | paste - {shlex.quote(tseqs)} | paste - {shlex.quote(matches)} "
            f"> {shlex.quote(str(output[0]))}"
        )
        shell(f"rm -f {shlex.quote(pseqs)} {shlex.quote(tseqs)} {shlex.quote(matches)}")


rule check_coverage:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        mapped=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.mapped.temp"
    output:
        f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.mapped"
    run:
        shell("mv '{input.mapped}' '{output}'")


############################################
# ML evaluation and final output
############################################

rule prepare_input:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        mapped=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.mapped",
        prev=_select_prev_eval,
        ref="target_seqs/original/{target}.fa",
        features=_select_init_feat
    output:
        f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.input"
    params:
        ref_type=lambda wc: "on" if (wc.virus == wc.target or (EVALUATE and wc.target == PRIMARY_TARGET)) else "off",
        prev_arg=lambda wc, input: (
            f"--prev '{input.prev[0]}'"
            if input.prev else ""
        ),
        # Design on-target pairing must yield pairs; stop with an explanation if
        # not. Off-target references are expected to yield none, and evaluate
        # mode still reports (0 coverage, with a warning) instead of stopping.
        fail_arg=lambda wc: "--fail-if-empty" if wc.virus == wc.target else ""
    shell:
        "primercast prepare-input "
        "--in '{input.mapped}' {params.prev_arg} --out '{output}' "
        "--ref '{input.ref}' --reftype {params.ref_type} "
        "--features '{input.features}' --params '{PARAMS}' {params.fail_arg}"


rule evaluate:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        inp=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.input",
        ref="target_seqs/original/{target}.fa"
    output:
        f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.eval"
    threads:
        min(2, MAX_CORES)
    resources:
        gpu=1
    params:
        ref_type=lambda wc: "on" if (wc.virus == wc.target or (EVALUATE and wc.target == PRIMARY_TARGET)) else "off",
        # Design: stop if no target is predicted to amplify. Evaluate mode
        # records it and warns instead.
        fail_arg=lambda wc: "--fail-if-empty" if wc.virus == wc.target else ""
    shell:
        "primercast evaluate "
        "--in '{input.inp}' --out '{output}' "
        "--ref '{input.ref}' --reftype {params.ref_type} "
        "--threads {threads} {params.fail_arg}"


rule rescue_evaluate:
    wildcard_constraints:
        virus="[^./]+",
        target=ALL_TARGETS_PATTERN
    input:
        eval=f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.eval",
        report_dir=lambda wc: (
            f"{RUN_DIR}/{wc.virus}" if EVALUATE
            else []
        ),
        fasta=lambda wc: (
            f"{RUN_DIR}/{wc.virus}.fa" if EVALUATE
            else f"{RUN_DIR}/{wc.virus}_init.fa"
        ),
        ref="target_seqs/original/{target}.fa",
        features=lambda wc: (
            f"{RUN_DIR}/{wc.virus}.feat" if EVALUATE
            else f"{RUN_DIR}/{wc.virus}_init.feat"
        ),
        probe_csv_on=lambda wc: (
            f"{RUN_DIR}/_{wc.target}/{wc.virus}.{wc.target}.probe.csv"
            if EVALUATE and EVAL_HAS_PROBE else []
        ),
        probe_fa=lambda wc: (
            f"{RUN_DIR}/{wc.virus}_probes.fa"
            if EVALUATE and EVAL_HAS_PROBE else []
        )
    output:
        touch(f"{RUN_DIR}/_{{target}}/{{virus}}.{{target}}.eval.rescue_done")
    params:
        ref_type=lambda wc: "on" if (wc.virus == wc.target or (EVALUATE and wc.target == PRIMARY_TARGET)) else "off",
        report_dir=lambda wc: (
            f"{RUN_DIR}/{wc.virus}" if EVALUATE
            else ""
        ),
        probe_args=lambda wc, input: (
            f"--probe-mapping-on {shlex.quote(str(input.probe_csv_on))} "
            f"--probe-seqs {shlex.quote(str(input.probe_fa))}"
            if EVALUATE and EVAL_HAS_PROBE else ""
        )
    threads:
        min(4, MAX_CORES)
    shell:
        "primercast rescue-evaluate "
        "--eval '{input.eval}' --report-dir '{params.report_dir}' "
        "--fasta '{input.fasta}' "
        "--ref '{input.ref}' --features '{input.features}' "
        "--params '{PARAMS}' --reftype {params.ref_type} "
        "--threads {threads} {params.probe_args}"


if PROBE_MODE:
    rule filter_primer_list:
        wildcard_constraints:
            virus=TARGETS_PATTERN
        input:
            res=lambda wc: _eval_path(wc.virus),
            init=f"{RUN_DIR}/{{virus}}_init.fa",
            probe_mapping=f"{RUN_DIR}/_{{virus}}/{{virus}}.{{virus}}.probe.csv",
            probe_seqs=f"{RUN_DIR}/{{virus}}_probe.fa",
            probe_pair_csv=f"{RUN_DIR}/_{{virus}}/{{virus}}.{{virus}}.probe_pair_assignments.csv"
        output:
            fasta=f"{RUN_DIR}/{{virus}}_filt.fa",
            csv=f"{RUN_DIR}/{{virus}}_filt.csv",
            probe_csv=f"{RUN_DIR}/{{virus}}_filt_probes.csv",
            probe_fasta=f"{RUN_DIR}/{{virus}}_filt_probes.fa"
        shell:
            "primercast filter --init '{input.init}' --scores '{input.res}' "
            "--out '{output.fasta}' --params '{PARAMS}' "
            "--probe-mapping '{input.probe_mapping}' "
            "--probe-seqs '{input.probe_seqs}' "
            "--probe-pair-csv '{input.probe_pair_csv}' "
            "--probe-out '{output.probe_csv}' && "
            "touch '{output.probe_fasta}'"
else:
    rule filter_primer_list:
        wildcard_constraints:
            virus=TARGETS_PATTERN
        input:
            res=lambda wc: _eval_path(wc.virus),
            init=f"{RUN_DIR}/{{virus}}_init.fa"
        output:
            fasta=f"{RUN_DIR}/{{virus}}_filt.fa",
            csv=f"{RUN_DIR}/{{virus}}_filt.csv"
        shell:
            "primercast filter --init '{input.init}' --scores '{input.res}' "
            "--out '{output.fasta}' --params '{PARAMS}'"
