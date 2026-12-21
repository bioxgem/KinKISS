#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""KinKISS three-axis map  --  從 SS 表 + PDB 檔 畫出三軸圖（SVG）。

一個點 = 一個 cluster 在某一支軸上的位置：
  半徑  = 該群所有 (SS x 結構) 觀測，到該口袋區域的距離中位數（Å）
  顏色  = 該群在這一區域「有氫鍵」的觀測佔多少比例（五級）
  標號  = cluster 編號
三支軸 = ATP1-2（上）/ ATP4-5（右下）/ HAP1-3（左下）。
所有 cluster 一律畫成同樣大小的圓；沒有任何有效觀測的 cluster 不可能有位置，
會列在輸出 xlsx 的 not_drawn 分頁並在終端機警告，不會偷偷消失。

用法（最小）：
    python kinkiss_3axis.py --ss-table my_ss.xlsx --pdb-dir pdb_files/ --out figure.svg

SS 表每一列 = 一個 (SS x 結構) 觀測，欄位：
    cluster       群編號（整數）
    ss_smiles     SS 的 SMILES（別名 rationale_smiles / smiles）
    pdb           PDB ID（4 碼）
    ligand_id     該結構裡配體的 3 碼 HET code（別名 compound_id）
    ligand_smiles 該配體完整的 SMILES（別名 compound_smiles）
    chain         （選填）偏好的蛋白鏈

流程：把每個結構疊合到參考激酶 1O6K（口袋 Cα）-> 把配體 SMILES 對到晶體配體 ->
找 SS 在配體上的位置 -> 量到各口袋 anchor 的距離 -> 查 PDBe（Arpeggio）氫鍵 ->
彙整每個 cluster -> 畫圖。細節見 README.md。
"""
import argparse
import json
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd

warnings.simplefilter("ignore")
HERE = Path(__file__).resolve().parent

# ------------------------------------------------------------------ 常數
AXES = [("ATP1-2", 90.0,  ["ATP1", "ATP2"]),
        ("ATP4-5", -30.0, ["ATP4", "ATP5"]),
        ("HAP1-3", 210.0, ["HAP1", "HAP2", "HAP3"])]
ANCHOR_NAMES = ["ATP1", "ATP2", "ATP3", "ATP4", "ATP5", "HAP1", "HAP2", "HAP3"]
D_MAX = 18.0           # 外圈到這裡為止，更遠的畫在最外緣
R_BREAK = 0.62         # gate 距離落在半徑的 62%
MAX_MATCHES = 20
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
         "THR TRP TYR VAL MSE SEC PYL".split())
# (顏色名, 填色, 外框, 圖例)；比例分級預設 > .75 / > .50 / > .25 / >= .10 / 其餘
BINS = [("red",   "#E8685C", "#A8281C"),
        ("lred",  "#F6B8B0", "#D9534A"),
        ("gray",  "#C9C9C9", "#7A7A7A"),
        ("lblue", "#BFD9F2", "#4A90D0"),
        ("blue",  "#6FA8DC", "#2F6DA8")]
GRAPH = "https://www.ebi.ac.uk/pdbe/graph-api"
APIV2 = "https://www.ebi.ac.uk/pdbe/api/v2"
UA = "KinKISS-3axis-toolkit"

_REF = json.load(open(HERE / "reference.json"))
REF_SEQ = _REF["ref_seq"]
REF_CA = np.array(_REF["ref_ca"])
ANCHORS = {k: np.array(v["xyz"]) for k, v in _REF["anchors"].items()}
HINGE_REF_CA = REF_CA[[84, 85, 86]]        # 1O6K chain A 的 E230 / Y231 / A232（hinge）


# ------------------------------------------------------------------ 幾何
def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def superpose(ref_seq, ref_ca, seq, ca, anchors_xyz, pocket_r=15.0):
    """序列比對起手，逐步剔除位移大的對子，再對口袋 Cα 做 ICP。回傳 R, t, rmsd, 配上的口袋 Cα 數。"""
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner()
    al.mode = "global"
    al.open_gap_score = -10
    al.extend_gap_score = -0.5
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aln = al.align(ref_seq, seq)[0]
    I, J = map(np.array, zip(*[(i, j) for (rs, re_), (qs, qe) in zip(*aln.aligned)
                               for i, j in zip(range(rs, re_), range(qs, qe))]))
    m = np.ones(len(I), bool)
    for cut in (8, 6, 4, 3, 3, 3):
        R, t = kabsch(ca[J[m]], ref_ca[I[m]])
        d = np.linalg.norm(ca[J] @ R.T + t - ref_ca[I], axis=1)
        nm = d <= cut
        if nm.sum() >= 30:
            m = nm
    center = np.mean(list(anchors_xyz), axis=0)
    pocket = np.where(np.linalg.norm(ref_ca - center, axis=1) <= pocket_r)[0]
    for _ in range(15):
        Xq = ca @ R.T + t
        D = np.linalg.norm(ref_ca[pocket][:, None] - Xq[None], axis=2)
        jj = D.argmin(1)
        dd = D.min(1)
        ok = dd <= 3.0
        R, t = kabsch(ca[jj[ok]], ref_ca[pocket][ok])
    Xq = ca @ R.T + t
    dd = np.linalg.norm(ref_ca[pocket][:, None] - Xq[None], axis=2).min(1)
    ok = dd <= 3.0
    return R, t, float(np.sqrt(np.mean(dd[ok] ** 2))), int(ok.sum())


def distance_bonds(L, tol=0.45):
    rc = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57,
          "CL": 1.02, "BR": 1.20, "I": 1.39, "B": 0.84}
    X = np.array([a["xyz"] for a in L])
    B = []
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            r = rc.get(L[i]["elem"].upper(), 0.8) + rc.get(L[j]["elem"].upper(), 0.8)
            if np.linalg.norm(X[i] - X[j]) <= r + tol:
                B.append((L[i]["idx"], L[j]["idx"]))
    return B


def _skeleton(mol):
    """每個鍵都當單鍵、不管芳香性／電荷／氫 -> 只剩元素與連接關係的骨架圖。"""
    from rdkit import Chem
    m = Chem.RWMol(mol)
    if m.GetNumAtoms():
        Chem.Kekulize(m, clearAromaticFlags=True)
    for a in m.GetAtoms():
        a.SetIsAromatic(False)
        a.SetFormalCharge(0)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for b in m.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
        b.SetIsAromatic(False)
    return m.GetMol()


def map_smiles_to_ligand(smiles, L):
    """把配體 SMILES 對到晶體配體（只看元素與連接，PDB 的鍵級不可信）。
    回傳 (SMILES mol, 每個 SMILES 原子的座標, 每個 SMILES 原子的 PDB atom name)；對不上回傳 (mol, None, None)。"""
    from rdkit import Chem
    dm = Chem.MolFromSmiles(smiles)
    if dm is None:
        return None, None, None
    lm = Chem.RWMol()
    pos = {}
    for a in L:
        el = a["elem"].capitalize() if len(a["elem"]) > 1 else a["elem"]
        pos[a["idx"]] = lm.AddAtom(Chem.Atom(el))
    for i, j in distance_bonds(L):
        if lm.GetBondBetweenAtoms(pos[i], pos[j]) is None:
            lm.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)
    for a in lm.GetAtoms():
        a.SetNoImplicit(True)
    lm = lm.GetMol()
    X = np.array([a["xyz"] for a in L])
    mt = lm.GetSubstructMatch(_skeleton(dm))
    if not mt or dm.GetNumHeavyAtoms() != lm.GetNumAtoms():
        return dm, None, None
    return dm, X[list(mt)], [L[j]["name"] for j in mt]


# ------------------------------------------------------------------ 讀結構
def find_structure_file(pdb_dir, pdb):
    p = pdb.lower()
    for f in Path(pdb_dir).iterdir():
        if f.stem.lower() == p and f.suffix.lower() in (".cif", ".mmcif", ".pdb", ".ent"):
            return f
    return None


def download_cif(pdb_dir, pdb):
    f = Path(pdb_dir) / f"{pdb.lower()}.cif"
    try:
        req = Request(f"https://files.rcsb.org/download/{pdb.lower()}.cif", headers={"User-Agent": UA})
        with urlopen(req, timeout=120) as r:
            txt = r.read().decode(errors="ignore")
        if txt.startswith("data_"):
            f.write_text(txt)
            time.sleep(0.25)
            return f
    except Exception:
        pass
    return None


def load_structure(path, ligand_id, want_chain):
    """回傳 seq, 口袋 Cα 座標, 配體原子 list, 鏈 id, 該鏈的殘基 list。"""
    from Bio.PDB import MMCIFParser, PDBParser
    from Bio.PDB.Polypeptide import index_to_one, three_to_index
    parser = MMCIFParser(QUIET=True) if Path(path).suffix.lower() in (".cif", ".mmcif") else PDBParser(QUIET=True)
    model = next(iter(parser.get_structure("x", str(path))))
    ligs = [r for r in model.get_residues() if r.get_resname() == ligand_id]
    if not ligs:
        raise ValueError(f"ligand {ligand_id} not in {Path(path).name}")
    chains = {ch.id: [r for r in ch if "CA" in r and r.id[0] == " "] for ch in model}
    chains = {k: v for k, v in chains.items() if len(v) >= 100}
    if not chains:
        raise ValueError("no protein chain with >= 100 CA")
    best = None
    for lig in ligs:
        lx = np.array([a.coord for a in lig if a.element != "H"])
        for cid_, cas in chains.items():
            X = np.array([r["CA"].coord for r in cas])
            d = float(np.min(np.linalg.norm(X[:, None] - lx[None], axis=2)))
            pref = 0 if (want_chain and cid_ == want_chain) else 1
            if best is None or (pref, d) < (best[0], best[1]):
                best = (pref, d, cid_, cas, lig)
    _, _, chain, cas, lig = best

    def one(r):
        try:
            return index_to_one(three_to_index(r.get_resname()))
        except Exception:
            return "X"
    seq = "".join(one(r) for r in cas)
    ca = np.array([r["CA"].coord for r in cas], float)
    latoms = []
    for a in [a for a in lig if a.element != "H"]:
        el = (a.element or "").strip() or "".join(c for c in a.get_id() if c.isalpha())[:1]
        latoms.append(dict(idx=len(latoms), name=a.get_id(), elem=el, xyz=a.coord.astype(float)))
    return seq, ca, latoms, chain, cas


def hinge_residues(cas, ca_ref):
    d = np.linalg.norm(ca_ref[:, None] - HINGE_REF_CA[None], axis=2)
    out = set()
    for j, dd in zip(d.argmin(0), d.min(0)):
        if dd <= 4.0:
            out.add(int(cas[j].id[1]))
    return out


# ------------------------------------------------------------------ PDBe 氫鍵
def _get(url, tries=3):
    for i in range(tries):
        try:
            with urlopen(Request(url, headers={"User-Agent": UA}), timeout=60) as r:
                return json.loads(r.read().decode())
        except HTTPError as e:
            if e.code == 404:
                return None
            if i == tries - 1:
                raise
        except (URLError, TimeoutError, json.JSONDecodeError):
            if i == tries - 1:
                raise
        time.sleep(1.5 * (i + 1))
    return None


def fetch_pdbe(pdb, ligand_ids, cache_dir, offline):
    """PDBe 逐原子交互作用（Arpeggio）。快取成 {cache}/{pdb}.json，回傳該 json（或 None）。"""
    f = Path(cache_dir) / f"{pdb.lower()}.json"
    if f.exists():
        return json.loads(f.read_text())
    if offline:
        return None
    p = pdb.lower()
    bm = _get(f"{GRAPH}/pdb/bound_molecules/{p}")
    copies = []
    for b in (bm or {}).get(p, []):
        for lg in b["composition"]["ligands"]:
            if lg.get("chem_comp_id") in ligand_ids:
                copies.append((lg["chain_id"], lg["author_residue_number"], lg["chem_comp_id"]))
    if not copies:
        j = {"pdb": pdb, "status": "ligand not among bound molecules", "copies": []}
    else:
        out = []
        for ch, rn, comp in copies:
            iv = _get(f"{APIV2}/pdb/bound_ligand_interactions/{p}/{ch}/{rn}?preserve_case=true")
            recs = (iv or {}).get(p, [])
            out.append({"chain_id": ch, "author_residue_number": rn, "chem_comp_id": comp,
                        "interactions": recs[0]["interactions"] if recs else []})
        j = {"pdb": pdb, "status": "ok", "copies": out}
    Path(cache_dir).mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(j))
    return j


def hbond_records(j):
    """-> (list of (配體原子名 set, 殘基號, 殘基名, 交互作用種類 set, 距離), copy 的鏈) 或 (None, None)"""
    if not j or j.get("status") != "ok" or not j.get("copies"):
        return None, None
    cp = max(j["copies"], key=lambda c: len(c["interactions"]))
    recs = []
    for i in cp["interactions"]:
        e = i.get("end", {})
        rn = e.get("chem_comp_id")
        if rn not in AA:                        # 水、金屬、別的配體一律不算
            continue
        det = set(i.get("interaction_details") or [])
        if not (det & {"hbond", "polar"}):
            continue
        recs.append((set(i.get("ligand_atoms") or []), int(e.get("author_residue_number")),
                     rn, det, i.get("distance")))
    return recs, cp.get("chain_id")


# ------------------------------------------------------------------ 一個結構的全部 SS
def process_job(job):
    """job = dict(pdb, ligand_id, ligand_smiles, chain, ss_list, pdb_dir, cache_dir, offline, download, gate)
    回傳 list of dict，每個 SS 一列（status = ok 或失敗原因）。"""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    base = dict(pdb=job["pdb"].upper(), ligand_id=job["ligand_id"])
    rows = []

    def fail(why):
        return [dict(base, ss_smiles=s, status=why) for s in job["ss_list"]]
    try:
        f = find_structure_file(job["pdb_dir"], job["pdb"])
        if f is None and job["download"]:
            f = download_cif(job["pdb_dir"], job["pdb"])
        if f is None:
            return fail("structure file not found")
        seq, ca, L, chain, cas = load_structure(f, job["ligand_id"], job["chain"])
        R, t, rmsd, nca = superpose(REF_SEQ, REF_CA, seq, ca, ANCHORS.values())
        ca_ref = ca @ R.T + t
        for a in L:
            a["xyz"] = a["xyz"] @ R.T + t
        dm, Xd, names = map_smiles_to_ligand(job["ligand_smiles"], L)
        if dm is None:
            return fail("ligand SMILES cannot be parsed")
        if Xd is None:
            return fail("ligand graph does not match the ligand SMILES")
        recs, pdbe_chain = hbond_records(fetch_pdbe(job["pdb"], {job["ligand_id"]}, job["cache_dir"], job["offline"]))
        have_hb = recs is not None
        hinge = hinge_residues(cas, ca_ref)
        gate = job["gate"]
        A = {lab: np.array([ANCHORS[k] for k in ks]) for lab, _, ks in AXES}
        for s in job["ss_list"]:
            q = Chem.MolFromSmiles(s)
            if q is None:
                rows.append(dict(base, ss_smiles=s, status="SS SMILES cannot be parsed"))
                continue
            ms = dm.GetSubstructMatches(q, maxMatches=MAX_MATCHES)
            if not ms:
                rows.append(dict(base, ss_smiles=s, status="SS not found in ligand"))
                continue
            dmin = {k: min(float(np.linalg.norm(Xd[list(m)] - ANCHORS[k], axis=1).min()) for m in ms)
                    for k in ANCHOR_NAMES}
            gates = {lab: False for lab, _, _ in AXES}
            hits = []
            for m in ms:
                X = Xd[list(m)]
                inr = {lab: float(np.linalg.norm(X[:, None] - A[lab][None], axis=2).min()) <= gate
                       for lab, _, _ in AXES}
                mn = {names[i] for i in m}
                hb_any = hb_hin = False
                for lat, resnum, resname, det, dist in (recs or []):
                    if not (lat & mn) or "hbond" not in det:
                        continue
                    hb_any = True
                    hb_hin |= resnum in hinge
                    hits.append(f"{resname}{resnum}:{dist}")
                gates["ATP1-2"] |= inr["ATP1-2"] and hb_hin       # 第 1 箱：要和 hinge 殘基有氫鍵
                gates["ATP4-5"] |= inr["ATP4-5"] and hb_any
                gates["HAP1-3"] |= inr["HAP1-3"] and hb_any
            r = dict(base, ss_smiles=s, chain=chain, pdbe_chain=pdbe_chain, pocket_rmsd=round(rmsd, 2),
                     n_pocket_ca=nca, n_matches=len(ms),
                     hbond_partners=";".join(sorted(set(hits))),
                     status="ok" if have_hb else "no PDBe record")
            for lab, _, ks in AXES:
                r[f"d_{lab}"] = round(min(dmin[k] for k in ks), 2)
                r[f"hb_{lab}"] = bool(gates[lab])
            rows.append(r)
    except Exception as e:  # noqa: BLE001
        return fail(f"error {type(e).__name__}: {e}")
    return rows


# ------------------------------------------------------------------ 輸入表
ALIASES = {"cluster": ["cluster", "cluster_id", "群"],
           "ss_smiles": ["ss_smiles", "rationale_smiles", "smiles", "ss"],
           "pdb": ["pdb", "pdb_id"],
           "ligand_id": ["ligand_id", "compound_id", "het", "het_code", "comp_id"],
           "ligand_smiles": ["ligand_smiles", "compound_smiles"],
           "chain": ["chain", "pdb_chain", "dataset_chain"]}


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
            if nm.lower() in low:
                out[key] = df[low[nm.lower()]]
                break
    need = ["cluster", "ss_smiles", "pdb", "ligand_id", "ligand_smiles"]
    miss = [k for k in need if k not in out]
    if miss:
        sys.exit(f"[錯誤] SS 表缺少欄位：{', '.join(miss)}。需要：cluster, ss_smiles, pdb, ligand_id, ligand_smiles"
                 f"（選填 chain）。目前欄位：{list(df.columns)}")
    t = pd.DataFrame(out)
    if "chain" not in t:
        t["chain"] = ""
    t = t.dropna(subset=need).copy()
    t["cluster"] = t.cluster.astype(int)
    for c in ("ss_smiles", "pdb", "ligand_id", "ligand_smiles", "chain"):
        t[c] = t[c].astype(str).str.strip()
    t.loc[t.chain.str.lower().isin(["nan", "none"]), "chain"] = ""
    return t.drop_duplicates(["cluster", "ss_smiles", "pdb", "ligand_id"]).reset_index(drop=True)


# ------------------------------------------------------------------ 彙整
def level(p, cuts):
    c1, c2, c3, c4 = cuts
    if p > c1:
        return "red"
    if p > c2:
        return "lred"
    if p > c3:
        return "gray"
    if p >= c4:
        return "lblue"
    return "blue"


def summarise(tab, res):
    """res = process_job 的所有列；回傳 (cluster 表, 觀測表, 沒畫的 cluster)"""
    obs = tab.merge(pd.DataFrame(res), on=["ss_smiles", "pdb_u", "ligand_id"], how="left", suffixes=("", "_r"))
    ok = obs[obs.status == "ok"]
    rows = []
    for c, g in ok.groupby("cluster"):
        r = dict(cluster=int(c), n_obs=len(g), n_SS=int(g.ss_smiles.nunique()))
        for lab, _, _ in AXES:
            r[f"d_{lab}"] = float(g[f"d_{lab}"].median())
            r[f"share_hbond_{lab}"] = float(g[f"hb_{lab}"].mean())
        rows.append(r)
    cl = pd.DataFrame(rows)
    allc = pd.DataFrame({"cluster": sorted(tab.cluster.unique())})
    allc["n_SS_in_table"] = allc.cluster.map(tab.groupby("cluster").ss_smiles.nunique())
    allc["n_rows_in_table"] = allc.cluster.map(tab.groupby("cluster").size())
    missing = allc[~allc.cluster.isin(cl.cluster if len(cl) else [])].copy()
    why = (obs[obs.status != "ok"].groupby("cluster").status.agg(lambda s: "; ".join(f"{k} x{v}" for k, v in s.value_counts().items())))
    missing["reasons"] = missing.cluster.map(why)
    return cl, obs, missing


# ------------------------------------------------------------------ 畫圖
def radius(d, gate, rb=R_BREAK):
    d = np.asarray(d, float)
    inner = rb * np.clip(d, 0, gate) / gate
    outer = rb + (1 - rb) * np.clip((d - gate) / (D_MAX - gate), 0, 1)
    return np.where(d <= gate, inner, outer)


def beeswarm(r, d):
    """沿著軸排好之後，把會撞在一起的點往垂直方向推開。"""
    off = np.zeros(len(r))
    placed = []
    for i in np.argsort(r):
        ri = float(r[i])
        near = [(rp, op) for rp, op in placed if abs(ri - rp) < d]
        k, done = 0, False
        while not done:
            for cand in ([0.0] if k == 0 else [k * d * .92, -k * d * .92]):
                if all((ri - rp) ** 2 + (cand - op) ** 2 >= d * d for rp, op in near):
                    off[i] = cand
                    placed.append((ri, cand))
                    done = True
                    break
            k += 1
            if k > 60:
                off[i] = 0.0
                placed.append((ri, 0.0))
                break
    return off


def draw(cl, out_svg, title, gate, cuts):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams["svg.fonttype"] = "none"
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    n_cl = len(cl)
    rb = R_BREAK
    if n_cl <= 30:
        side, lim, s_lo, fs = 7.2, 1.32, 300, 8.0
    elif n_cl <= 60:
        side, lim, s_lo, fs = 9.6, 1.62, 173, 6.2
    else:
        side, lim, s_lo, fs = 12.0, 1.95, 94, 4.6
    scale = 1.0
    for _ in range(6):
        unit = side * 72 / (2 * lim)
        coll = 2 * np.sqrt(scale * s_lo / np.pi) / unit * 1.04
        place, ext = {}, 0.0
        for lab, deg, _ in AXES:
            a = np.radians(deg)
            ux, uy, px, py = np.cos(a), np.sin(a), -np.sin(a), np.cos(a)
            sub = cl.sort_values(f"d_{lab}").reset_index(drop=True)
            rr = radius(sub[f"d_{lab}"].to_numpy(), gate, rb)
            off = beeswarm(rr, coll)
            xs, ys = rr * ux + off * px, rr * uy + off * py
            place[lab] = (sub, xs, ys)
            ext = max(ext, float(np.abs(np.r_[xs, ys]).max()))
        if ext + 1.2 * coll <= lim or scale <= .3:
            break
        scale *= .72

    fig, ax = plt.subplots(figsize=(side, side))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim + .04)
    th = np.linspace(0, 2 * np.pi, 400)
    for a, style in [(1, ":"), (2, ":"), (6, ":"), (10, ":"), (14, ":"), (18, "-")]:
        if a <= gate:
            continue
        r = float(radius(a, gate, rb))
        ax.plot(r * np.cos(th), r * np.sin(th), ls=style, lw=.8, color="#CCCCCC", zorder=0)
    for a in (1, 2):
        if a < gate:
            r = float(radius(a, gate, rb))
            ax.plot(r * np.cos(th), r * np.sin(th), ls=":", lw=.8, color="#CCCCCC", zorder=0)
    rg = float(radius(gate, gate, rb))
    ax.plot(rg * np.cos(th), rg * np.sin(th), ls="--", lw=1.8, color="#777777", zorder=1)

    style = {k: (f, e) for k, f, e in BINS}
    counts = {k: 0 for k, _, _ in BINS}
    for lab, deg, _ in AXES:
        a = np.radians(deg)
        ux, uy = np.cos(a), np.sin(a)
        ax.plot([0, ux], [0, uy], lw=1.4, color="#999999", zorder=1)
        ax.annotate(lab, (1.15 * ux, 1.15 * uy), ha="center", va="center", fontsize=13, fontweight="bold")
        sub, xs, ys = place[lab]
        for (_, row), x, y in zip(sub.iterrows(), xs, ys):
            lv = level(float(row[f"share_hbond_{lab}"]), cuts)
            counts[lv] += 1
            fill, edge = style[lv]
            ax.scatter([x], [y], s=scale * s_lo, facecolors=fill, edgecolors=edge, linewidths=1.2,
                       marker="o", zorder=3)
            ax.annotate(f"{int(row.cluster)}", (x, y), ha="center", va="center",
                        fontsize=fs * np.sqrt(scale), color="#111111", fontweight="bold", zorder=4)
    ticks = [v for v in (1, 2, 3, 6, 10, 14, 18) if v != 3 or abs(gate - 3) < 1e-9]
    ticks = sorted(set(ticks) | {round(gate, 2) if gate == int(gate) else gate})
    for v in ticks:
        r = float(radius(v, gate, rb))
        ax.annotate(f"{v:g}", (0, r), xytext=(9, 0), textcoords="offset points", fontsize=7.5,
                    color="#999999", va="center")
    ax.annotate("Å", (0, float(radius(18, gate, rb))), xytext=(9, 13), textcoords="offset points",
                fontsize=8, color="#999999", va="center")
    ax.scatter([0], [0], s=18, color="#444444", zorder=3)

    c1, c2, c3, c4 = cuts
    labs = [f"> {c1*100:g} %", f"{c2*100:g} – {c1*100:g} %", f"{c3*100:g} – {c2*100:g} %",
            f"{c4*100:g} – {c3*100:g} %", f"< {c4*100:g} %"]
    handles = [Line2D([], [], marker="o", ls="", ms=11, mfc=f, mec=e, mew=1.4, label=lb)
               for (_, f, e), lb in zip(BINS, labs)]
    handles.append(Line2D([], [], ls="--", lw=1.6, color="#777777", label=f"{gate:g} Å  (in-region cutoff)"))
    ax.legend(handles=handles, frameon=False, fontsize=9.5, loc="lower center", bbox_to_anchor=(.5, -.095),
              ncol=3, handletextpad=.5, columnspacing=1.6,
              title="Share of observations H-bonded in that region", title_fontsize=9.5)
    ax.set_title(title, fontsize=13, pad=34)
    ax.annotate("radius = median distance to the region (Å)\nlabel = cluster id", (.5, 1.002),
                xycoords="axes fraction", ha="center", va="bottom", fontsize=9, color="#555555")
    fig.tight_layout()
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)
    return counts


# ------------------------------------------------------------------ 主程式
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="KinKISS 三軸圖：從 SS 表 + PDB 檔畫出每個 cluster 在 ATP1-2 / ATP4-5 / HAP1-3 三個口袋區域的位置與氫鍵比例（SVG）。")
    ap.add_argument("--ss-table", required=True, help="SS 表（.xlsx / .csv / .tsv），欄位見 README")
    ap.add_argument("--pdb-dir", required=True, help="放 PDB / mmCIF 檔的資料夾（檔名 = PDB ID，例如 1iep.cif）")
    ap.add_argument("--out", required=True, help="輸出 SVG 檔名，例如 figure.svg")
    ap.add_argument("--sheet", default=None, help="xlsx 的分頁名稱（預設第一頁）")
    ap.add_argument("--title", default=None, help="圖的標題（預設：N SS → K clusters）")
    ap.add_argument("--gate", type=float, default=3.0, help="判定「在該區域」的距離門檻 Å（預設 3.0）")
    ap.add_argument("--levels", default="0.75,0.5,0.25,0.10",
                    help="氫鍵比例分五級的四個切點，由高到低（預設 0.75,0.5,0.25,0.10）")
    ap.add_argument("--cache-dir", default=None, help="PDBe 氫鍵快取資料夾（預設：<輸出資料夾>/pdbe_cache）")
    ap.add_argument("--offline", action="store_true", help="不連網；只用快取裡已有的 PDBe 氫鍵")
    ap.add_argument("--download", action="store_true", help="PDB 檔缺的話，從 RCSB 下載 mmCIF 到 --pdb-dir")
    ap.add_argument("--jobs", type=int, default=1, help="平行處理的結構數（預設 1）")
    a = ap.parse_args(argv)

    out = Path(a.out)
    if out.suffix.lower() != ".svg":
        sys.exit("[錯誤] --out 必須是 .svg（本工具只輸出 SVG）")
    out.parent.mkdir(parents=True, exist_ok=True)
    pdb_dir = Path(a.pdb_dir)
    if not pdb_dir.is_dir():
        sys.exit(f"[錯誤] 找不到 PDB 資料夾：{pdb_dir}")
    cache_dir = Path(a.cache_dir) if a.cache_dir else out.parent / "pdbe_cache"
    cuts = [float(x) for x in a.levels.split(",")]
    if len(cuts) != 4 or sorted(cuts, reverse=True) != cuts:
        sys.exit("[錯誤] --levels 需要四個由高到低的數字，例如 0.75,0.5,0.25,0.10")

    tab = read_table(a.ss_table, a.sheet)
    tab["pdb_u"] = tab.pdb.str.upper()
    print(f"SS 表：{len(tab)} 列 | {tab.ss_smiles.nunique()} 個 SS | {tab.cluster.nunique()} 個 cluster | "
          f"{tab.pdb.nunique()} 個 PDB", flush=True)

    jobs = []
    for (pdb, lig, smi, ch), g in tab.groupby(["pdb", "ligand_id", "ligand_smiles", "chain"], sort=False):
        jobs.append(dict(pdb=pdb, ligand_id=lig, ligand_smiles=smi, chain=ch, ss_list=list(g.ss_smiles.unique()),
                         pdb_dir=str(pdb_dir), cache_dir=str(cache_dir), offline=a.offline,
                         download=a.download, gate=a.gate))
    res = []
    if a.jobs > 1:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            for n, r in enumerate(ex.map(process_job, jobs), 1):
                res += r
                if n % 25 == 0 or n == len(jobs):
                    print(f"  結構 {n}/{len(jobs)}", flush=True)
    else:
        for n, j in enumerate(jobs, 1):
            res += process_job(j)
            if n % 25 == 0 or n == len(jobs):
                print(f"  結構 {n}/{len(jobs)}", flush=True)
    resdf = pd.DataFrame(res)
    resdf["pdb_u"] = resdf.pdb
    cl, obs, missing = summarise(tab, resdf.drop(columns=["pdb"]))
    if cl.empty:
        sys.exit("[錯誤] 沒有任何有效觀測，畫不出圖。請看觀測表的 status 欄位（用 --offline 時沒有快取也會這樣）。")

    n_ss = int(tab.ss_smiles.nunique())
    title = a.title or f"{n_ss} SS  →  {tab.cluster.nunique()} clusters"
    counts = draw(cl, out, title, a.gate, cuts)

    for lab, _, _ in AXES:
        cl[f"level_{lab}"] = [level(p, cuts) for p in cl[f"share_hbond_{lab}"]]
    xlsx = out.with_name(out.stem + "_data.xlsx")
    with pd.ExcelWriter(xlsx) as w:
        cl.to_excel(w, "clusters", index=False)
        obs.drop(columns=["pdb_u"]).to_excel(w, "observations", index=False)
        missing.to_excel(w, "not_drawn", index=False)
    print(f"\n畫了 {len(cl)} 個 cluster（SS 表共 {tab.cluster.nunique()} 個）→ {out}")
    print(f"資料表 → {xlsx}")
    bad = obs[obs.status != "ok"]
    if len(bad):
        print(f"\n{len(bad)} / {len(obs)} 列觀測沒有算出來：")
        print(bad.status.str.slice(0, 80).value_counts().to_string())
    if len(missing):
        print(f"\n[警告] {len(missing)} 個 cluster 沒有任何有效觀測，沒有位置可畫：{missing.cluster.tolist()}")
        print("       原因見 xlsx 的 not_drawn 分頁。")


if __name__ == "__main__":
    main()
