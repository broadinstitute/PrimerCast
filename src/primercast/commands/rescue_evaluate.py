"""Rescue evaluate: re-evaluate decision=0 targets with a subset reference."""

import argparse
import ast
import json
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter
from sklearn.preprocessing import MultiLabelBinarizer

from primercast.utils.diagnostics import RESCUE_SUFFIX, SUFFIX, append_step


def register(subparsers):
    """Register the rescue-evaluate subcommand."""
    parser = subparsers.add_parser(
        "rescue-evaluate",
        help="Re-evaluate failed targets with subset reference",
        description=(
            "After initial evaluation, re-run bowtie2 + ML on targets with "
            "decision=0 using a smaller reference. This avoids bowtie2 -k "
            "saturation on large references. On-target only."
        ),
    )
    parser.add_argument("--eval", dest="eval_path", required=True,
                        help="Path to .eval file (derives .full and .rescue.json)")
    parser.add_argument("--report-dir", dest="report_dir", required=True,
                        help="Directory containing per-primer-set .xlsx reports")
    parser.add_argument("--fasta", required=True, help="Primer FASTA file")
    parser.add_argument("--ref", required=True, help="Reference FASTA file")
    parser.add_argument("--features", required=True, help="Primer features file")
    parser.add_argument("--params", required=True, help="Parameters file")
    parser.add_argument("--reftype", required=True, choices=["on", "off"])
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--probe-mapping-on", dest="probe_mapping_on", default=None,
                        help="On-target probe mapping CSV (for probe validation in rescue report)")
    parser.add_argument("--probe-seqs", dest="probe_seqs", default=None,
                        help="Probe FASTA file (for probe validation in rescue report)")
    parser.set_defaults(func=run)


def _find_failed_targets(report_dir):
    """Find seq_ids with decision=0 across all xlsx reports in report_dir."""
    report_dir = Path(report_dir)
    failed_ids = set()

    for xlsx in report_dir.glob("*.xlsx"):
        if xlsx.name.startswith("~$"):
            continue
        df = pd.read_excel(xlsx, sheet_name="detail")
        failed = df[df["decision"] == 0]
        failed_ids.update(failed["seq_id"].tolist())

    return failed_ids


def _extract_sequences(ref_path, target_ids, output_path):
    """Extract specific sequences from a FASTA file."""
    records = [r for r in SeqIO.parse(ref_path, "fasta") if r.id in target_ids]
    with open(output_path, "w") as f:
        SeqIO.write(records, f, "fasta")
    return len(records)


def _run_rescue_pipeline(primer_fa, subset_ref, features, params_file,
                         workdir, threads):
    """Run bowtie2 → sam2pairwise → process → prepare-input → evaluate.

    Returns path to rescue .eval, or None if no results.
    workdir is a persistent directory (not tmpdir).
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    index_prefix = str(workdir / "subset")

    subprocess.run(
        ["bowtie2-build", "--quiet", str(subset_ref), index_prefix],
        check=True,
    )

    n_seqs = sum(1 for line in open(subset_ref) if line.startswith(">"))
    k_value = 50000
    sam_file = workdir / "rescue.sam"

    subprocess.run([
        "bowtie2", "-x", index_prefix,
        "-U", str(primer_fa), "-f",
        "-p", str(threads), "--reorder",
        "-k", str(k_value),
        "--mp", "2,2", "--np", "2",
        "--rdg", "4,4", "--rfg", "4,4",
        "-L", "8", "-N", "1",
        "--score-min", "L,-0.6,-0.6",
        "--no-hd", "--no-unal",
        "-S", str(sam_file),
    ], check=True)

    if not sam_file.exists() or sam_file.stat().st_size == 0:
        return None

    parsed_file = workdir / "rescue.parsed"
    with open(sam_file) as fin, open(parsed_file, "w") as fout:
        subprocess.run(["sam2pairwise"], stdin=fin, stdout=fout, check=True)

    # process_map: extract pairwise alignment columns
    mapped_file = workdir / "rescue.mapped"
    pseqs = str(parsed_file) + ".pseq"
    tseqs = str(parsed_file) + ".tseq"
    matches = str(parsed_file) + ".match"

    pf = shlex.quote(str(parsed_file))
    sf = shlex.quote(str(sam_file))
    mf = shlex.quote(str(mapped_file))

    subprocess.run(f'awk "NR % 4 == 2" {pf} > {shlex.quote(pseqs)}',
                   shell=True, check=True)
    subprocess.run(f'awk "NR % 4 == 3" {pf} > {shlex.quote(matches)}',
                   shell=True, check=True)
    subprocess.run(f'awk "NR % 4 == 0" {pf} > {shlex.quote(tseqs)}',
                   shell=True, check=True)
    subprocess.run(
        f"cut -f1-4 {sf} | "
        f"paste - {shlex.quote(pseqs)} | "
        f"paste - {shlex.quote(tseqs)} | "
        f"paste - {shlex.quote(matches)} > {mf}",
        shell=True, check=True,
    )

    if not mapped_file.exists() or mapped_file.stat().st_size == 0:
        return None

    # prepare-input (no coverage check for rescue)
    input_file = workdir / "rescue.input"
    subprocess.run([
        "primercast", "prepare-input",
        "--in", str(mapped_file),
        "--out", str(input_file),
        "--ref", str(subset_ref),
        "--reftype", "on",
        "--features", str(features),
        "--params", str(params_file),
    ], check=True)

    if not input_file.exists() or input_file.stat().st_size == 0:
        return None

    # ML evaluate
    eval_out = workdir / "rescue.eval"
    subprocess.run([
        "primercast", "evaluate",
        "--in", str(input_file),
        "--out", str(eval_out),
        "--ref", str(subset_ref),
        "--reftype", "on",
        "--threads", str(threads),
    ], check=True)

    rescue_full = Path(f"{eval_out}.full")
    if not rescue_full.exists() or rescue_full.stat().st_size == 0:
        return None

    return eval_out


def _export_rescue_report(rescue_eval_path, ref_path, primer_fa, report_dir,
                          probe_mapping_on=None, probe_seqs=None):
    """Generate xlsx reports from rescue evaluation results."""
    from Bio import SeqIO
    names = []
    with open(primer_fa) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].strip()
                if name.endswith("_for"):
                    pair_id = name[:-4]
                    names.append(pair_id)

    if not names:
        return

    cmd = [
        "primercast", "export-report",
        "--on", str(rescue_eval_path),
        "--out", str(report_dir),
        "--names", *names,
        "--ref", str(ref_path),
    ]
    if probe_mapping_on and Path(probe_mapping_on).exists():
        cmd.extend(["--probe-mapping-on", str(probe_mapping_on)])
    if probe_seqs and Path(probe_seqs).exists():
        cmd.extend(["--probe-seqs", str(probe_seqs)])

    subprocess.run(cmd, check=True)


def _update_summary_sensitivity(summary_df, detail_df):
    """Update Sensitivity section in summary based on updated detail."""
    total = len(detail_df)
    positive = detail_df[detail_df["decision"] == 1]
    n_positive = len(positive)
    regressors = pd.to_numeric(positive["regressor"], errors="coerce").dropna()

    sens_row = None
    for i, row in summary_df.iterrows():
        if str(row.iloc[0]).strip() == "Sensitivity":
            sens_row = i
            break

    if sens_row is None:
        return

    # Data rows start 2 rows after "Sensitivity" header (header + column names)
    data_start = sens_row + 2

    # Find where Specificity starts (or end of data)
    spec_row = None
    for i in range(data_start, len(summary_df)):
        val = str(summary_df.iloc[i, 0]).strip()
        if val == "Specificity" or val == "":
            spec_row = i
            break

    if spec_row is None:
        spec_row = len(summary_df)

    for i in range(data_start, spec_row):
        target_name = summary_df.iloc[i, 0]
        if pd.isna(target_name) or str(target_name).strip() == "":
            continue
        summary_df.iloc[i, 1] = f"{n_positive} / {total}"
        if len(regressors) > 0:
            summary_df.iloc[i, 2] = str(round(regressors.mean(), 3))
            summary_df.iloc[i, 3] = str(round(regressors.median(), 3))
            summary_df.iloc[i, 4] = str(round(regressors.min(), 3))
            summary_df.iloc[i, 5] = str(round(regressors.max(), 3))


def _apply_detail_formatting(xlsx_path):
    """Apply Courier New font, column width 40, and wrap text to align columns."""
    wb = load_workbook(xlsx_path)
    ws = wb["detail"]
    courier = Font(name="Courier New")
    wrap = Alignment(wrap_text=True)

    align_cols = [
        idx for idx, cell in enumerate(ws[1], start=1)
        if "align" in str(cell.value)
    ]
    for col_idx in align_cols:
        col_letter = get_column_letter(col_idx)
        ws.column_dimensions[col_letter].width = 40
        for row in ws.iter_rows(min_row=2):
            cell = row[col_idx - 1]
            if cell.value:
                cell.font = courier
                cell.alignment = wrap

    wb.save(xlsx_path)


def _merge_final_xlsx(original_dir, rescue_dir):
    """Merge rescue results into original xlsx, saving as _final.xlsx.

    For each primer set: if a seq_id had decision=0 in the original but
    decision=1 in the rescue, replace that row with the rescue row.
    """
    original_dir = Path(original_dir)
    rescue_dir = Path(rescue_dir)
    updated_count = 0

    # Materialize the listing before writing anything: the merged workbooks
    # land in this same directory tree, and a lazy glob may or may not yield
    # files created while it is still running.
    for orig_xlsx in sorted(original_dir.glob("*.xlsx")):
        rescue_xlsx = rescue_dir / orig_xlsx.name
        if not rescue_xlsx.exists():
            continue

        orig_detail = pd.read_excel(orig_xlsx, sheet_name="detail")
        rescue_detail = pd.read_excel(rescue_xlsx, sheet_name="detail")

        rescue_improved = rescue_detail[rescue_detail["decision"] == 1]
        if rescue_improved.empty:
            continue

        improved_by_id = rescue_improved.set_index("seq_id")
        keep_original = {"seq_id", "target"}
        update_cols = [c for c in orig_detail.columns
                       if c in improved_by_id.columns and c not in keep_original]
        n_replaced = 0

        for idx, row in orig_detail.iterrows():
            if row["decision"] == 0 and row["seq_id"] in improved_by_id.index:
                for col in update_cols:
                    orig_detail.at[idx, col] = improved_by_id.at[row["seq_id"], col]
                n_replaced += 1

        if n_replaced == 0:
            continue

        orig_summary = pd.read_excel(orig_xlsx, sheet_name="summary",
                                      header=None)
        _update_summary_sensitivity(orig_summary, orig_detail)

        # Build the merged workbook inside rescue_dir (same filesystem, and
        # deleted below), then swap it over the original with os.replace,
        # which is atomic on POSIX. The previous version wrote
        # `<name>_final.xlsx` next to the original and renamed it in a second
        # pass, which had two problems: the report directory briefly listed
        # both files -- and that directory is exactly what the GUI results
        # page globs, so a user could select a name that then vanished -- and
        # the second pass matched `*_final.xlsx`, so a primer set genuinely
        # named `<something>_final` would be renamed over a real report.
        merged_path = rescue_dir / f"merged_{orig_xlsx.name}"
        with pd.ExcelWriter(merged_path, engine="openpyxl") as writer:
            orig_summary.to_excel(writer, sheet_name="summary",
                                  index=False, header=False)
            orig_detail.to_excel(writer, sheet_name="detail", index=False)

        _apply_detail_formatting(merged_path)
        os.replace(merged_path, orig_xlsx)

        updated_count += n_replaced
        print(f"  {orig_xlsx.name}: {n_replaced} row(s) rescued")

    if rescue_dir.exists():
        shutil.rmtree(rescue_dir)

    return updated_count


def _covered_targets(report_dir):
    """On-target seq_ids predicted to amplify (classifier=1) across all reports."""
    covered = set()
    for xlsx in Path(report_dir).glob("*.xlsx"):
        if xlsx.name.startswith("~$"):
            continue
        df = pd.read_excel(xlsx, sheet_name="detail")
        if "eval_type" in df.columns:
            df = df[df["eval_type"] == "on"]
        covered.update(df.loc[df["classifier"] == 1, "seq_id"])
    return covered


def _rescue_summary(target, n_failed, ref_total, rows_rescued, new_alignments):
    """Summary of a rescue re-evaluation, shown to the user as a warning."""
    text = (
        f"Rescue re-evaluation was triggered for {target}: {n_failed}/{ref_total} "
        f"target sequence(s) were not detected in the first pass (decision = 0), so "
        f"they were re-aligned against a smaller subset reference and scored again. "
    )
    if not new_alignments:
        text += "It found no new alignments; the report is unchanged."
    elif rows_rescued:
        text += (f"{rows_rescued} row(s) now pass (decision = 1) and were "
                 f"updated in the report.")
    else:
        text += "No rows improved; the report is unchanged."
    return {
        "target": target,
        "targets_reevaluated": n_failed,
        "reference_total": ref_total,
        "new_alignments": new_alignments,
        "rows_rescued": rows_rescued,
        "message": text,
    }


def _write_rescue_summary(eval_path, args, n_failed, ref_total, rows_rescued,
                          new_alignments):
    """Write ``<eval>.rescue.json`` and add the post-rescue coverage to the funnel."""
    target = Path(args.ref).stem
    summary = _rescue_summary(target, n_failed, ref_total, rows_rescued, new_alignments)
    Path(f"{eval_path}{RESCUE_SUFFIX}").write_text(json.dumps(summary, indent=2))
    print(f"WARNING: {summary['message']}", file=sys.stderr, flush=True)
    if rows_rescued:
        append_step(eval_path, "Predicted to amplify after rescue re-evaluation",
                    len(_covered_targets(args.report_dir)))


def run(args):
    """Run the rescue-evaluate command."""
    eval_path = Path(args.eval_path)
    # A summary from an earlier run would report a rescue that did not happen.
    Path(f"{eval_path}{RESCUE_SUFFIX}").unlink(missing_ok=True)

    if args.reftype != "on":
        print("Rescue only applies to on-target. Skipping.")
        return

    full_path = Path(f"{eval_path}.full")

    if not full_path.exists() or full_path.stat().st_size == 0:
        print("No .full file found. Skipping rescue.")
        return

    failed = _find_failed_targets(args.report_dir)

    if not failed:
        print("No decision=0 targets found. No rescue needed.")
        return

    ref_total = sum(1 for _ in SeqIO.parse(args.ref, "fasta"))
    print(f"Rescue: {len(failed)}/{ref_total} target(s) need re-evaluation.")

    rescue_dir = eval_path.parent / "rescue"
    rescue_dir.mkdir(parents=True, exist_ok=True)
    subset_ref = rescue_dir / "subset.fa"

    n_extracted = _extract_sequences(args.ref, failed, subset_ref)
    print(f"  Extracted {n_extracted} sequence(s) to subset reference.")

    rescue_eval = _run_rescue_pipeline(
        primer_fa=args.fasta,
        subset_ref=subset_ref,
        features=args.features,
        params_file=args.params,
        workdir=rescue_dir,
        threads=args.threads,
    )
    # The subset re-run's own diagnostics would be read as the main run's.
    for stale in rescue_dir.glob(f"*{SUFFIX}"):
        stale.unlink()

    if rescue_eval is None:
        print("  Rescue produced no new alignments.")
        _write_rescue_summary(eval_path, args, n_extracted, ref_total, 0, False)
        return

    print(f"  Rescue eval saved to {rescue_eval}")

    # Generate rescue probe mapping using wobble-aware matching
    rescue_probe_csv = None
    probe_seqs_path = getattr(args, 'probe_seqs', None)
    if probe_seqs_path and Path(probe_seqs_path).exists():
        rescue_probe_csv = rescue_dir / "rescue.probe.csv"
        rescue_full = Path(f"{rescue_eval}.full")
        subprocess.run([
            "primercast", "evaluate-probe",
            "--probe-fa", str(probe_seqs_path),
            "--eval-full", str(rescue_full),
            "--ref", str(subset_ref),
            "--out", str(rescue_probe_csv),
        ], check=True)
        print(f"  Rescue probe mapping saved to {rescue_probe_csv}")

    rescue_report_dir = Path(args.report_dir) / "rescue"
    _export_rescue_report(
        rescue_eval_path=str(rescue_eval),
        ref_path=str(subset_ref),
        primer_fa=args.fasta,
        report_dir=str(rescue_report_dir),
        probe_mapping_on=str(rescue_probe_csv) if rescue_probe_csv else None,
        probe_seqs=probe_seqs_path,
    )
    print(f"  Rescue xlsx reports saved to {rescue_report_dir}")

    n_updated = _merge_final_xlsx(args.report_dir, str(rescue_report_dir))
    if n_updated:
        print(f"  Total {n_updated} row(s) updated in _final.xlsx files.")
    else:
        print("  No rows improved by rescue.")
    _write_rescue_summary(eval_path, args, n_extracted, ref_total, n_updated, True)
