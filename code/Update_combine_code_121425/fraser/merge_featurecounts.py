#!/usr/bin/env python3
import argparse
import pandas as pd
from pathlib import Path

def read_featurecounts(path: str):
    p = Path(path)
    if (not p.exists()) or p.stat().st_size == 0:
        return None, None

    # 读取第一行（通常是 "# Program:featureCounts ..."），保留给输出兼容旧 R 脚本的 skip=1
    first_line = None
    with p.open("r") as f:
        first_line = f.readline().rstrip("\n")

    # 用 comment='#' 跳过所有注释行
    df = pd.read_csv(p, sep="\t", comment="#", dtype=str)
    # 把 count 列转成数值更稳（但 meta 列仍是 str）
    # featureCounts 的前 6 列一般是: Geneid Chr Start End Strand Length
    return first_line, df

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--se", required=True, help="subread_count.se.txt (can be empty/nonexistent)")
    ap.add_argument("--pe", required=True, help="subread_count.pe.txt (can be empty/nonexistent)")
    ap.add_argument("--out", required=True, help="merged output path")
    args = ap.parse_args()

    se_header, se_df = read_featurecounts(args.se)
    pe_header, pe_df = read_featurecounts(args.pe)

    if se_df is None and pe_df is None:
        raise SystemExit("[FATAL] Both SE and PE featureCounts outputs are missing/empty.")

    # 选择一个模板来固定行顺序（非常关键，避免后面 R 里 cbind 错位）
    header_line = se_header if se_df is not None else pe_header
    tmpl = se_df if se_df is not None else pe_df

    # featureCounts 输出前 6 列通常是 meta 列
    meta_cols = list(tmpl.columns[:6])
    gene_col = meta_cols[0]

    out_df = tmpl[meta_cols].copy()

    def add_counts(src_df):
        nonlocal out_df
        if src_df is None:
            return
        # 检查 Geneid 集合一致（同一个 SAF 跑出来应该一致）
        if set(src_df[gene_col]) != set(out_df[gene_col]):
            raise SystemExit("[FATAL] Geneid sets differ between SE and PE outputs. Are you sure both used the same SAF?")
        # 按模板顺序重排
        src_df = src_df.set_index(gene_col).loc[out_df[gene_col]].reset_index()
        count_cols = list(src_df.columns[6:])
        for c in count_cols:
            out_df[c] = src_df[c].astype(str)

    # 先加 SE 的样本列，再加 PE 的样本列（顺序无所谓）
    add_counts(se_df)
    add_counts(pe_df)

    # 写出：保留第一行 "# Program..."，让你旧的 fread(skip=1) 不会炸
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as f:
        if header_line and header_line.startswith("#"):
            f.write(header_line + "\n")
        else:
            # 如果输入没有注释行，也给一行占位，兼容 skip=1 的旧习惯
            f.write("# Program:featureCounts (merged)\n")
        out_df.to_csv(f, sep="\t", index=False)

if __name__ == "__main__":
    main()
