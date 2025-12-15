#!/usr/bin/env python3
import argparse
import os
import re
import pandas as pd

TRUE_SET = {"true", "t", "1", "yes", "y"}
FALSE_SET = {"false", "f", "0", "no", "n", ""}

def parse_bool(x, default=False):
    if x is None:
        return default
    if pd.isna(x):
        return default
    s = str(x).strip().lower()
    if s in TRUE_SET:
        return True
    if s in FALSE_SET:
        return False
    return default

def make_safe_id(sample_id: str) -> str:
    # approximate R's make.names: replace non [A-Za-z0-9_] with "."
    s = re.sub(r"[^0-9A-Za-z_]", ".", sample_id)
    if re.match(r"^[0-9]", s):
        s = "X" + s
    return s

def normalize_library_type(x: str, default="SE") -> str:
    s = ("" if x is None else str(x)).strip().lower()
    if s in {"se", "single", "single-end", "single_end", "singleend"}:
        return "SE"
    if s in {"pe", "paired", "paired-end", "paired_end", "pairedend"}:
        return "PE"
    if s == "":
        return default
    raise ValueError(f"Unrecognized LibraryType: {x!r} (expect SE/PE)")

def read_star_sj(sj_path: str):
    # STAR SJ.out.tab columns (1-based intron start/end)
    cols = [
        "seqnames", "start", "end", "strand_code",
        "motif", "annotated", "unique_map", "multi_map", "overhang"
    ]
    df = pd.read_csv(sj_path, sep="\t", header=None, names=cols)

    for c in ["start", "end", "strand_code", "unique_map", "multi_map", "overhang"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df.dropna(subset=["start", "end", "strand_code", "unique_map", "multi_map", "overhang"])

    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    df["strand_code"] = df["strand_code"].astype(int)

    strand_map = {0: "*", 1: "+", 2: "-"}
    df["strand"] = df["strand_code"].map(strand_map).fillna("*")

    df["split_reads"] = df["unique_map"] + df["multi_map"]
    df["width"] = df["end"] - df["start"]
    return df[["seqnames", "start", "end", "width", "strand", "split_reads", "overhang"]]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample_info", required=True,
                    help="TSV with columns: runID, sampleID, bam_filepath, Do_DROP, LibraryType")
    ap.add_argument("--qc_base", default="/storage/liu/SW/ShinyTaco/freze2024Sep/qc_data",
                    help="Base dir contains per-sample folders named by sampleID")
    ap.add_argument("--do_drop_default", default="false",
                    help="If Do_DROP empty/NA/unrecognized, treat as true/false (default false)")
    ap.add_argument("--librarytype_default", default="SE",
                    help="If LibraryType is empty, use this (SE or PE). Default SE.")

    ap.add_argument("--mode", choices=["cohort", "nplus1"], default="cohort")
    ap.add_argument("--case_sampleID", default=None,
                    help="Only for mode=nplus1: include this sample as case even if Do_DROP is FALSE")

    ap.add_argument("--min_junction_reads", type=int, default=3)
    ap.add_argument("--min_overhang", type=int, default=10)
    
    # [Critical Change]: Increased default from 5 to 10 to include chr10-chr22
    ap.add_argument("--max_chr_name_len", type=int, default=6)

    ap.add_argument("--flank", type=int, default=5)
    ap.add_argument("--out_dir", required=True)

    args = ap.parse_args()

    do_drop_default = str(args.do_drop_default).strip().lower() in TRUE_SET
    lib_default = str(args.librarytype_default).strip().upper()
    if lib_default not in {"SE", "PE"}:
        raise SystemExit("[FATAL] --librarytype_default must be SE or PE")

    os.makedirs(args.out_dir, exist_ok=True)

    info = pd.read_csv(args.sample_info, sep="\t", dtype=str).fillna("")

    required = {"runID", "sampleID", "bam_filepath"}
    missing = required - set(info.columns)
    if missing:
        raise SystemExit(f"[FATAL] sample_info missing columns: {sorted(missing)}")

    if "Do_DROP" not in info.columns:
        info["Do_DROP"] = ""
    if "LibraryType" not in info.columns:
        info["LibraryType"] = ""

    info["Do_DROP_bool"] = info["Do_DROP"].apply(lambda x: parse_bool(x, default=do_drop_default))

    # normalize LibraryType
    try:
        info["LibraryType_norm"] = info["LibraryType"].apply(lambda x: normalize_library_type(x, default=lib_default))
    except ValueError as e:
        raise SystemExit(f"[FATAL] {e}")

    keep = info["Do_DROP_bool"].copy()
    if args.mode == "nplus1":
        if not args.case_sampleID:
            raise SystemExit("[FATAL] mode=nplus1 requires --case_sampleID")
        keep = keep | (info["sampleID"] == args.case_sampleID)

    sel = info.loc[keep].copy()
    if sel.shape[0] < 2 and args.mode == "cohort":
        raise SystemExit("[FATAL] cohort mode needs >=2 samples (after Do_DROP filter).")
    if sel.shape[0] < 2 and args.mode == "nplus1":
        raise SystemExit("[FATAL] nplus1 mode needs >=2 samples (case + at least 1 reference).")

    sel["sampleID_safe"] = sel["sampleID"].apply(make_safe_id)
    sel["pID"] = "p_" + sel["sampleID_safe"]

    # locate SJ.out.tab
    sj_paths = []
    for _, r in sel.iterrows():
        sampleID = r["sampleID"]
        sj = os.path.join(args.qc_base, sampleID, "star", f"{sampleID}.SJ.out.tab")
        if not os.path.exists(sj):
            raise SystemExit(f"[FATAL] SJ.out.tab not found: {sj}")
        sj_paths.append(sj)
    sel["sj_path"] = sj_paths

    # write sample_map + bam lists
    sample_map_path = os.path.join(args.out_dir, "sample_map.tsv")
    sel[["runID", "sampleID", "sampleID_safe", "pID", "LibraryType_norm", "bam_filepath", "sj_path"]].to_csv(
        sample_map_path, sep="\t", index=False
    )

    bam_list_all = os.path.join(args.out_dir, "bam_list.txt")
    sel["bam_filepath"].to_csv(bam_list_all, index=False, header=False)

    bam_list_se = os.path.join(args.out_dir, "bam_list.se.txt")
    bam_list_pe = os.path.join(args.out_dir, "bam_list.pe.txt")
    sel.loc[sel["LibraryType_norm"] == "SE", "bam_filepath"].to_csv(bam_list_se, index=False, header=False)
    sel.loc[sel["LibraryType_norm"] == "PE", "bam_filepath"].to_csv(bam_list_pe, index=False, header=False)

    # read SJ and build long table
    long_rows = []
    for _, r in sel.iterrows():
        df = read_star_sj(r["sj_path"])
        df = df[(df["split_reads"] >= args.min_junction_reads) & (df["overhang"] >= args.min_overhang)]
        # Filter logic here uses args.max_chr_name_len
        df = df[df["seqnames"].astype(str).str.len() < args.max_chr_name_len]
        df = df[["seqnames", "start", "end", "width", "strand", "split_reads"]].copy()
        df["sample"] = r["pID"]
        df = df.rename(columns={"split_reads": "count"})
        long_rows.append(df)

    all_long = pd.concat(long_rows, axis=0, ignore_index=True)

    wide = (
        all_long
        .pivot_table(
            index=["seqnames", "start", "end", "width", "strand"],
            columns="sample",
            values="count",
            aggfunc="sum",
            fill_value=0
        )
        .reset_index()
    )

    # splice site IDs: include chr+pos+strand+role to avoid collisions
    wide["start_key"] = list(zip(wide["seqnames"], wide["start"], wide["strand"], ["start"] * len(wide)))
    wide["end_key"]   = list(zip(wide["seqnames"], wide["end"],   wide["strand"], ["end"]   * len(wide)))
    site_keys = pd.unique(pd.concat([wide["start_key"], wide["end_key"]], ignore_index=True))

    site_keys_sorted = sorted(site_keys, key=lambda x: (x[0], int(x[1]), x[2], x[3]))
    site_to_id = {k: i + 1 for i, k in enumerate(site_keys_sorted)}

    wide["startID"] = wide["start_key"].map(site_to_id)
    wide["endID"]   = wide["end_key"].map(site_to_id)
    wide = wide.drop(columns=["start_key", "end_key"])

    junctions_path = os.path.join(args.out_dir, "junctions.tsv")
    sample_cols = [c for c in wide.columns if c.startswith("p_")]
    wide = wide[["seqnames", "start", "end", "width", "strand", "startID", "endID"] + sample_cols]
    wide.to_csv(junctions_path, sep="\t", index=False)

    # splicesites + SAF
    ss_rows = []
    saf_rows = []
    flank = args.flank

    for k in site_keys_sorted:
        chrom, pos, strand, role = k
        pos = int(pos)
        spliceSiteID = site_to_id[k]

        if role == "start":
            ss_start = max(1, pos - 1)
            ss_end = pos
        else:
            ss_start = pos
            ss_end = pos + 1

        if strand == "-":
            ss_type = "Acceptor" if role == "start" else "Donor"
        else:
            ss_type = "Donor" if role == "start" else "Acceptor"

        ss_rows.append([chrom, ss_start, ss_end, 2, strand, spliceSiteID, ss_type])

        saf_strand = strand if strand in {"+", "-"} else "+"
        saf_start = max(1, ss_start - flank)
        saf_end = ss_end + flank
        saf_rows.append([spliceSiteID, chrom, saf_start, saf_end, saf_strand])

    splicesites_path = os.path.join(args.out_dir, "splicesites.tsv")
    pd.DataFrame(ss_rows, columns=["seqnames", "start", "end", "width", "strand", "spliceSiteID", "type"]).to_csv(
        splicesites_path, sep="\t", index=False
    )

    saf_path = os.path.join(args.out_dir, "saf.tsv")
    pd.DataFrame(saf_rows, columns=["GeneID", "Chr", "Start", "End", "Strand"]).to_csv(
        saf_path, sep="\t", index=False
    )

    print("[DONE]")
    print("  sample_map.tsv     :", sample_map_path)
    print("  bam_list.txt       :", bam_list_all)
    print("  bam_list.se.txt    :", bam_list_se)
    print("  bam_list.pe.txt    :", bam_list_pe)
    print("  junctions.tsv      :", junctions_path)
    print("  splicesites.tsv    :", splicesites_path)
    print("  saf.tsv            :", saf_path)

if __name__ == "__main__":
    main()