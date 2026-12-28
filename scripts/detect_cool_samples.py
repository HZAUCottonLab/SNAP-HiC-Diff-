#!/usr/bin/env python3
# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-03（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 检测样本输入为cool或mcool，生成跳过或转换的处理记录。

"""
Detect cool sample formats and determine conversion actions.
Reads input manifest, determines if each sample needs conversion (.cool -> .mcool).
Outputs a TSV with action column: SKIP or CONVERT.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description="Detect cool sample formats.")
    p.add_argument("--input", required=True, help="Input manifest TSV (sample_id, cool_uri, assembly)")
    p.add_argument("--output", required=True, help="Output detect manifest TSV")
    p.add_argument("--log", required=True, help="Log file path")
    return p.parse_args()


def detect_action(cool_uri):
    """Determine conversion action based on file extension."""
    if cool_uri.endswith(".mcool"):
        return "SKIP"
    elif cool_uri.endswith(".cool"):
        return "CONVERT"
    else:
        return "UNKNOWN"


def main():
    args = parse_args()

    with open(args.log, "w") as log_f:
        log_f.write("")
        print(f"[detect_cool_samples] Input: {args.input}")

        df = pd.read_csv(args.input, sep="\t")
        df["action"] = df["cool_uri"].apply(detect_action)

        unknown = df[df["action"] == "UNKNOWN"]
        if not unknown.empty:
            for _, row in unknown.iterrows():
                msg = f"[WARN] Unknown extension: {row['sample_id']} ({row['cool_uri']})"
                print(msg, file=sys.stderr)
                log_f.write(msg + "\n")

        df_out = df[["sample_id", "cool_uri", "assembly", "action"]]
        Path(args.output).parent.mkdir(parents=True, exist_ok=True)
        df_out.to_csv(args.output, sep="\t", index=False)

        n_samples = len(df)
        n_skip = (df["action"] == "SKIP").sum()
        n_convert = (df["action"] == "CONVERT").sum()
        print(f"[detect_cool_samples] Done: {n_samples} samples ({n_skip} skip, {n_convert} convert)")


if __name__ == "__main__":
    main()
