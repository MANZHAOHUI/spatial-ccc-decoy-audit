# =============================================================================
# 28_commot_worker_prenormalized.py
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Role: called by 28_tutorial_cellchat_commot.R (do not run on its own). Runs COMMOT on the stMLnet tutorial section with exactly the
#   functions of 23_commot_worker.py (single-pair runs, cluster_communication summaries, label permutations, mechanism metrics), with two
#   differences only:
#   (1) the tutorial distributes normalised expression, not counts, so the exported matrix is used as it is (no normalize_total / log1p);
#   (2) the tutorial is a single section, so the work is split across processes by signalling edge: every chunk holds all pairs of its edges,
#       and the permutation sequence depends only on the seed and the labels, so chunking does not change any value.
# Input (written by R script 28): <in_dir>/pairs_unique.csv, edge_sets.csv, sections.csv, <in_dir>/<section>/counts.mtx, genes.txt, spots.csv.
# Output: <out_dir>/<section>.csv (rows = section x edge x pair set, columns as in script 23); <out_dir>/<section>.done; <log_file>.
# =============================================================================
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys
import shutil
import argparse
import time
import importlib.util
import multiprocessing as mp
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("w23", os.path.join(_here, "23_commot_worker.py"))
w23 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(w23)


def load_section_prenormalized(sec_dir):
    """As w23.load_section, but the exported values are already normalised and are used unchanged."""
    import anndata
    M = scipy.io.mmread(os.path.join(sec_dir, "counts.mtx")).tocsc().T.tocsr().astype(float)   # spots x genes
    with open(os.path.join(sec_dir, "genes.txt"), encoding="utf-8") as f:
        genes = [l.strip() for l in f if l.strip()]
    spots = pd.read_csv(os.path.join(sec_dir, "spots.csv"))
    if M.shape != (len(spots), len(genes)):
        raise RuntimeError(f"{sec_dir}: matrix shape {M.shape} does not match {len(spots)} spots and {len(genes)} genes")
    ad = anndata.AnnData(X=sp.csr_matrix(M), obs=pd.DataFrame(index=spots["barcode"].astype(str).to_numpy()), var=pd.DataFrame(index=genes))
    ad.obsm["spatial"] = spots[["x_um", "y_um"]].to_numpy(float)
    ad.obs["niche"] = spots["niche"].astype(str).to_numpy()
    return ad


w23.load_section = load_section_prenormalized


def run_chunk(job):
    sec, a = job
    try:
        return w23.run_section((sec, a))
    except Exception:
        import traceback
        return sec, "error:\n" + traceback.format_exc(), 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in_dir", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--log", required=True)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--dis_thr", type=float, required=True)
    ap.add_argument("--nperm", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--n_check", type=int, default=2)
    ap.add_argument("--settings", required=True)
    a = vars(ap.parse_args())
    os.makedirs(a["out_dir"], exist_ok=True)
    import commot, ot, scanpy, anndata
    import importlib.metadata as md
    w23.log(a["log"], "Python " + sys.version.split()[0] + "; commot " + md.version("commot") + "; POT " + ot.__version__ +
            "; scanpy " + scanpy.__version__ + "; anndata " + anndata.__version__ + "; numpy " + np.__version__ + "; pandas " + pd.__version__)
    secs = pd.read_csv(os.path.join(a["in_dir"], "sections.csv"))["section"].astype(str).tolist()
    if len(secs) != 1:
        raise SystemExit("expected exactly one section")
    sec = secs[0]
    done = os.path.join(a["out_dir"], sec + ".done")
    if os.path.exists(done) and open(done, encoding="utf-8").read().strip() == a["settings"]:
        w23.log(a["log"], f"{sec}: already done with these settings, skipped")
        return
    es = pd.read_csv(os.path.join(a["in_dir"], "edge_sets.csv"))
    pu = pd.read_csv(os.path.join(a["in_dir"], "pairs_unique.csv"))
    edges = es["edge"].drop_duplicates().tolist()
    k = max(1, a["workers"])
    jobs = []
    for c in range(k):
        ed = set(edges[c::k])
        es_c = es[es["edge"].isin(ed)]
        pu_c = pu[pu["pair_id"].isin(es_c["pair_id"])]
        cdir = os.path.join(a["out_dir"], f"_chunk{c}")
        shutil.rmtree(cdir, ignore_errors=True)
        os.makedirs(os.path.join(cdir, "in", sec))
        for f in ["counts.mtx", "genes.txt", "spots.csv"]:
            shutil.copy(os.path.join(a["in_dir"], sec, f), os.path.join(cdir, "in", sec, f))
        es_c.to_csv(os.path.join(cdir, "in", "edge_sets.csv"), index=False)
        pu_c.to_csv(os.path.join(cdir, "in", "pairs_unique.csv"), index=False)
        pd.DataFrame({"section": [sec]}).to_csv(os.path.join(cdir, "in", "sections.csv"), index=False)
        ac = dict(a, in_dir=os.path.join(cdir, "in"), out_dir=os.path.join(cdir, "out"))
        os.makedirs(ac["out_dir"])
        jobs.append((sec, ac))
        w23.log(a["log"], f"chunk {c}: {es_c['edge'].nunique()} edges, {len(pu_c)} gene pairs")
    t0 = time.time()
    if k > 1:
        with mp.Pool(k) as pool:
            res = pool.map(run_chunk, jobs)
    else:
        res = [run_chunk(jobs[0])]
    bad = [r for r in res if str(r[1]).startswith("error")]
    for r in bad:
        w23.log(a["log"], f"[error] {r[1]}")
    if bad:
        sys.exit(1)
    out = pd.concat([pd.read_csv(os.path.join(j[1]["out_dir"], sec + ".csv")) for j in jobs], ignore_index=True)
    if out["edge"].nunique() != len(edges) or len(out) != len(es):
        raise SystemExit(f"chunk outputs incomplete: {out['edge'].nunique()} edges, {len(out)} rows (expected {len(edges)}, {len(es)})")
    out.to_csv(os.path.join(a["out_dir"], sec + ".csv"), index=False)
    for j in jobs:
        shutil.rmtree(os.path.dirname(j[1]["in_dir"]), ignore_errors=True)
    with open(done, "w", encoding="utf-8") as f:
        f.write(a["settings"])
    w23.log(a["log"], f"{sec}: {len(out)} rows, {(time.time() - t0) / 60:.1f} min")


if __name__ == "__main__":
    mp.freeze_support()
    main()
