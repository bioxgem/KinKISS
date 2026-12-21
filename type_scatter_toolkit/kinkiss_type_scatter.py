#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""KinKISS Type 1 vs Type 2 散布圖  --  每個 cluster 一個點（SVG）。

x = 該 cluster 裡所有 SS 的 Type-2 陽性數相加 / N2 (%)
y = 該 cluster 裡所有 SS 的 Type-1 陽性數相加 / N1 (%)
顏色 = cluster 裡的 SS 來自哪些模型（tag）：
    只有 all 模型 (3)             橘
    含 type1 模型（1 或 1+3）     藍
    含 type2 模型（2 或 2+3）     綠
    同時含 type1 與 type2         灰（預設不畫，--show-mixed 才畫）
左圖 = 全範圍（虛線方框標出放大區），右圖 = 放大左下角。

用法（最小）：
    python kinkiss_type_scatter.py --ss-table per_SS.xlsx --n-type1 1975 --n-type2 222 --out figure.svg

SS 表每一列 = 一個 SS，欄位：
    smiles   SS 的 SMILES（別名 ss_smiles / rationale_smiles）  只用來計數，不做化學運算
    cluster  群編號（整數）
    tag      這個 SS 來自哪個模型：1 = type1 模型、2 = type2 模型、3 = all 模型
             （別名 tag_type_model）
    t1       這個 SS 的 Type-1 陽性數（別名 type1_pos / type1_positive）
    t2       這個 SS 的 Type-2 陽性數（別名 type2_pos / type2_positive）
"""
import argparse
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt  # noqa: E402

# 填色照指定；外框用同色系深一階，不然淺色在白底上幾乎看不見
BLUE, GREEN, ORANGE, GREY = "#DEEBF7", "#E2F0D9", "#FBE5D6", "#A5A5A5"
EDGE = {BLUE: "#2E75B6", GREEN: "#548235", ORANGE: "#C55A11", GREY: "#595959"}
LINE_GREY, ZOOM_C = "#9AA3A8", "#595959"
DOT, FS = 42, 6.4
G_ALL, G_T1, G_T2, G_MIX = "all only (3)", "contains type1 (1 or 1+3)", "contains type2 (2 or 2+3)", "contains type1 + type2"
GROUP_COLOR = {G_ALL: ORANGE, G_T1: BLUE, G_T2: GREEN, G_MIX: GREY}

ALIASES = {"smiles": ["smiles", "ss_smiles", "rationale_smiles", "ss"],
           "cluster": ["cluster", "cluster_id"],
           "tag": ["tag", "tag_type_model"],
           "t1": ["t1", "type1_pos", "type1_positive", "n_type1"],
           "t2": ["t2", "type2_pos", "type2_positive", "n_type2"]}


def read_table(path, sheet):
    p = Path(path)
    ext = p.suffix.lower()
    if ext == ".csv":
        df = pd.read_csv(p)
    elif ext == ".tsv":
        df = pd.read_csv(p, sep="\t")
    else:
        df = pd.read_excel(p, sheet_name=sheet or 0)
    low = {str(c).strip().lower(): c for c in df.columns}
    out = {}
    for key, names in ALIASES.items():
        for nm in names:
            if nm in low:
                out[key] = df[low[nm]]
                break
    miss = [k for k in ALIASES if k not in out]
    if miss:
        sys.exit(f"[錯誤] SS 表缺少欄位：{', '.join(miss)}。需要：smiles, cluster, tag, t1, t2。目前欄位：{list(df.columns)}")
    t = pd.DataFrame(out)
    bad = t[["cluster", "tag", "t1", "t2"]].isna().any(axis=1)
    if bad.any():
        rows = ", ".join(str(i + 2) for i in t.index[bad][:5])
        sys.exit(f"[錯誤] SS 表有 {int(bad.sum())} 列的 cluster / tag / t1 / t2 是空的，請先補齊或刪掉（Excel 第 {rows} 列…）。")
    t["cluster"] = t.cluster.astype(int)
    t["tag"] = t.tag.astype(int)
    if not set(t.tag) <= {1, 2, 3}:
        sys.exit(f"[錯誤] tag 只能是 1 / 2 / 3，目前出現：{sorted(set(t.tag))}")
    return t


def group_of(tags):
    s = set(tags)
    if 1 in s and 2 in s:
        return G_MIX
    if 1 in s:
        return G_T1
    if 2 in s:
        return G_T2
    return G_ALL


def per_cluster(t, n1, n2):
    c = t.groupby("cluster").agg(n_SS=("smiles", "size"), n_type1=("t1", "sum"), n_type2=("t2", "sum"),
                                 tags=("tag", lambda v: "".join(str(x) for x in sorted(set(v))))).reset_index()
    c["type1_pct"] = 100 * c.n_type1 / n1
    c["type2_pct"] = 100 * c.n_type2 / n2
    c["group"] = [group_of(int(ch) for ch in s) for s in c.tags]
    return c


def nice_ceil(v):
    """往上取成好看的刻度上限（1 / 2 / 2.5 / 5 / 10 × 10^k）。"""
    if v <= 0:
        return 1.0
    e = 10 ** np.floor(np.log10(v))
    for m in (1, 1.2, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10):
        if m * e >= v:
            return float(m * e)
    return float(10 * e)


def place_labels(ax, fig, pts, labels, fontsize, r_dot):
    """貪婪擺放：每個標籤試幾個方向，挑第一個不撞到別的標籤和所有點的位置。擠不下就不標。"""
    fig.canvas.draw()
    bb = ax.get_window_extent()
    tr = ax.transData.transform
    P = np.array([tr((x, y)) for x, y in pts]) if len(pts) else np.zeros((0, 2))
    occupied = [(x - r_dot, y - r_dot, x + r_dot, y + r_dot) for x, y in P]
    order = sorted(range(len(labels)), key=lambda i: -(pts[i][0] + pts[i][1]))
    n_ok = 0
    for i in order:
        w = fontsize * 0.62 * len(labels[i]) * fig.dpi / 72
        h = fontsize * 1.05 * fig.dpi / 72
        px, py = P[i]
        best = None
        for d in (r_dot + 3, r_dot + 9, r_dot + 16):
            for ang in (90, 45, 135, 0, 180, 315, 225, 270):
                a = np.radians(ang)
                cx, cy = px + d * np.cos(a), py + d * np.sin(a)
                box = (cx - w / 2, cy - h / 2, cx + w / 2, cy + h / 2)
                if box[0] < bb.x0 + 1 or box[2] > bb.x1 - 1 or box[1] < bb.y0 + 1 or box[3] > bb.y1 - 1:
                    continue
                if any(not (box[2] < o[0] or box[0] > o[2] or box[3] < o[1] or box[1] > o[3]) for o in occupied):
                    continue
                best = (box, (d * np.cos(a), d * np.sin(a)))
                break
            if best:
                break
        if not best:
            continue
        occupied.append(best[0])
        dx, dy = best[1]
        ax.annotate(labels[i], pts[i], xytext=(dx * 72 / fig.dpi, dy * 72 / fig.dpi), textcoords="offset points",
                    ha="center", va="center", fontsize=fontsize, color="#333333", zorder=6)
        n_ok += 1
    return n_ok


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="KinKISS Type 1 vs Type 2 散布圖：每個 cluster 的 Type-1 / Type-2 陽性占比（SVG）。")
    ap.add_argument("--ss-table", required=True, help="SS 表（.xlsx / .csv / .tsv），欄位見檔案開頭說明")
    ap.add_argument("--n-type1", type=float, required=True, help="y 軸分母：Type 1 化合物總數（例如 1975）")
    ap.add_argument("--n-type2", type=float, required=True, help="x 軸分母：Type 2 化合物總數（例如 222）")
    ap.add_argument("--out", required=True, help="輸出 SVG，例如 figure.svg")
    ap.add_argument("--sheet", default=None, help="xlsx 的分頁名稱（預設第一頁）")
    ap.add_argument("--title", default=None, help="圖標題（預設自動產生）")
    ap.add_argument("--show-mixed", action="store_true", help="也畫同時含 type1 與 type2 的群（灰點，預設不畫）")
    ap.add_argument("--xlim", type=float, default=None, help="左圖 x 軸上限（預設依資料自動）")
    ap.add_argument("--ylim", type=float, default=None, help="左圖 y 軸上限（預設依資料自動）")
    ap.add_argument("--zoom", default=None, help="放大區的上限 'x,y'，例如 10,12（預設自動取涵蓋約 90%% 的群）")
    a = ap.parse_args(argv)

    out = Path(a.out)
    if out.suffix.lower() != ".svg":
        sys.exit("[錯誤] --out 必須是 .svg（本工具只輸出 SVG）")
    if a.n_type1 <= 0 or a.n_type2 <= 0:
        sys.exit("[錯誤] --n-type1 / --n-type2 必須大於 0")
    out.parent.mkdir(parents=True, exist_ok=True)

    t = read_table(a.ss_table, a.sheet)
    C = per_cluster(t, a.n_type1, a.n_type2)
    n_all = len(C)
    n_mixed = int((C.group == G_MIX).sum())
    S = C if a.show_mixed else C[C.group != G_MIX].reset_index(drop=True)
    if S.empty:
        sys.exit("[錯誤] 沒有可畫的 cluster（全部都同時含 type1 與 type2？可加 --show-mixed）。")
    if (S.type1_pct > 100).any() or (S.type2_pct > 100).any():
        print("[警告] 有 cluster 的占比超過 100 %：分母可能設太小，或同一個化合物被多個 SS 重複計數（這是預期的，見圖下註腳）。")

    xmax_data, ymax_data = float(S.type2_pct.max()), float(S.type1_pct.max())
    xlim = a.xlim or nice_ceil(xmax_data * 1.12)
    ylim = a.ylim or nice_ceil(ymax_data * 1.12)
    if a.zoom:
        try:
            zx, zy = (float(v) for v in a.zoom.split(","))
        except ValueError:
            sys.exit("[錯誤] --zoom 格式是 'x,y'，例如 10,12")
    else:
        zx = nice_ceil(float(np.quantile(S.type2_pct, 0.9)) * 1.05)
        zy = nice_ceil(float(np.quantile(S.type1_pct, 0.9)) * 1.05)
    zx, zy = min(zx, xlim), min(zy, ylim)
    in_zoom = (S.type2_pct < zx) & (S.type1_pct < zy)

    order = [g for g in (G_ALL, G_T1, G_T2, G_MIX) if g in set(S.group)]
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.9), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.2))

    def draw(ax, xl, yl, sel):
        hi = max(xl, yl)
        ax.plot([0, hi], [0, hi], ls="--", lw=1.2, color=LINE_GREY, zorder=1)
        for g in order:
            s = S[S.group == g]
            col = GROUP_COLOR[g]
            ax.scatter(s.type2_pct, s.type1_pct, s=DOT, c=col, alpha=1, lw=.9, edgecolor=EDGE[col], zorder=3, label=g)
        ax.set_xlim(-xl * .03, xl)
        ax.set_ylim(-yl * .03, yl)
        ax.set_xlabel(f"Type 2 positives summed / {a.n_type2:g}  (%)", fontsize=10.5)
        ax.set_ylabel(f"Type 1 positives summed / {a.n_type1:g}  (%)", fontsize=10.5)
        ax.tick_params(labelsize=9)
        ax.grid(color="#EDEFF1", lw=.8, zorder=0)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        d = S[sel]
        return [(r.type2_pct, r.type1_pct) for r in d.itertuples()], [str(int(r.cluster)) for r in d.itertuples()]

    p0, l0 = draw(axes[0], xlim, ylim, ((S.type2_pct > zx) | (S.type1_pct > zy)).to_numpy())
    axes[0].add_patch(plt.Rectangle((0, 0), zx, zy, fill=False, ec=ZOOM_C, lw=1.1, ls=":", zorder=4))
    axes[0].annotate("zoom region (right panel)", (zx, zy), xytext=(7, 5), textcoords="offset points",
                     fontsize=8.2, color=ZOOM_C)
    axes[0].set_title("Full range", fontsize=11, pad=8)
    axes[0].legend(fontsize=9, frameon=False, loc="lower right", borderpad=1.2,
                   title="tag_type_model present in cluster", title_fontsize=9)
    lab_sel = (in_zoom & ((S.type2_pct > zx * 0.08) | (S.type1_pct > zy * 2 / 15))).to_numpy()
    p1, l1 = draw(axes[1], zx, zy, lab_sel)
    axes[1].set_title(f"Zoom: lower-left ({int(in_zoom.sum())} clusters)", fontsize=11, pad=8)

    fig.suptitle(a.title or f"Type 1 vs Type 2 MCTS positives per cluster  (one dot = one cluster, n = {len(S)})",
                 fontsize=13, fontweight="bold")
    note = ("Dashed line: y = x. Positives = number of compounds of that class from which MCTS extracted the SS.\n"
            "Counts are summed over the SS in a cluster, so a compound hit by several SS is counted more than once. ")
    note += (f"{n_mixed} of {n_all} clusters containing both Type 1 and Type 2 SS are not shown."
             if not a.show_mixed and n_mixed else
             ("Clusters containing both Type 1 and Type 2 SS are drawn in grey." if a.show_mixed and n_mixed else ""))
    fig.text(.012, .012, note, fontsize=8.2, color="#555555")
    fig.subplots_adjust(left=.065, right=.985, top=.88, bottom=.165)
    r_dot = np.sqrt(DOT / np.pi) * fig.dpi / 72 + 1.5
    k0 = place_labels(axes[0], fig, p0, l0, FS, r_dot)
    k1 = place_labels(axes[1], fig, p1, l1, FS, r_dot)
    fig.savefig(out, format="svg")
    plt.close(fig)

    xlsx = out.with_name(out.stem + "_data.xlsx")
    with pd.ExcelWriter(xlsx) as w:
        C.sort_values("cluster").to_excel(w, sheet_name="per_cluster", index=False)
    print(f"SS 表：{len(t)} 個 SS | {n_all} 個 cluster（畫了 {len(S)}，同時含 type1 與 type2 的 {n_mixed} 群"
          f"{'已畫成灰點' if a.show_mixed else '未畫'}）")
    print(f"範圍：左圖 x≤{xlim:g} y≤{ylim:g}；放大區 x<{zx:g} y<{zy:g}（內含 {int(in_zoom.sum())} 群）")
    print(f"標籤：左圖 {k0}/{len(l0)}、右圖 {k1}/{len(l1)}（擠不下的不標，寧缺勿疊；完整數字見 xlsx）")
    print(f"圖 → {out}\n資料表 → {xlsx}")


if __name__ == "__main__":
    main()
