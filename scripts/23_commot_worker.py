# =============================================================================
# 23_commot_worker.py
# Project: multilayer spatial signalling networks in the Alzheimer's disease cortical microenvironment
# Role: called by 23_commot_decoy_audit.R (do not run on its own). For each Visium section, infer spot-to-spot communication pair by pair with COMMOT (Cang et al. Nat Methods 2023,
#   PyPI 0.0.3), then summarise to niche type pairs by COMMOT's cluster_communication rule and run label-permutation tests.
#   Real and decoy pairs are each run on their own (one pair per run), so that both are treated exactly alike (see the design notes in R script 23).
# Input (written by Part 1 of R script 23): <in_dir>/pairs_unique.csv, <in_dir>/edge_sets.csv, <in_dir>/sections.csv,
#   and for each section <in_dir>/<section>/counts.mtx, genes.txt, spots.csv.
# Output: <out_dir>/<section>.csv (each row = section x signalling edge x pair set); <out_dir>/<section>.done (completion marker containing the settings string);
#   <log_file> (progress and checks).
# =============================================================================
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")       # each worker process is single-threaded; parallelism is at the section level
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys
import types
# the Windows console defaults to GBK and cannot print characters such as 'µ'; output is UTF-8 throughout, to avoid crashing while printing the log
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
# COMMOT 0.0.3 loads karateclub on import, but only the downstream function communication_deg_clustering (GraphWave) uses it, and it is not called here;
# karateclub 1.3.3 requires numpy < 1.23, which conflicts with COMMOT's other dependencies, so an empty placeholder module is used.
sys.modules.setdefault("karateclub", types.ModuleType("karateclub"))
import argparse
import time
import traceback
import warnings
import multiprocessing as mp
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")


def log(path, msg):
    line = time.strftime("[%H:%M:%S] ") + msg
    with open(path, "a", encoding="utf-8") as f:
        f.write(line + "\n")
    print(line, flush=True)


def load_section(sec_dir):
    import anndata
    M = scipy.io.mmread(os.path.join(sec_dir, "counts.mtx")).tocsc().T.tocsr().astype(float)   # spots x genes
    with open(os.path.join(sec_dir, "genes.txt"), encoding="utf-8") as f:
        genes = [l.strip() for l in f if l.strip()]
    spots = pd.read_csv(os.path.join(sec_dir, "spots.csv"))
    if M.shape != (len(spots), len(genes)):
        raise RuntimeError(f"{sec_dir}: 计数矩阵维度 {M.shape} 与斑点数 {len(spots)}、基因数 {len(genes)} 不符")
    # as in the COMMOT tutorial: sc.pp.normalize_total (target total = median total count over all genes) followed by log1p.
    # only signalling-related genes are exported here, so the all-gene total count nUMI written by the R side is used for scaling; the result equals normalize_total on the full gene matrix.
    tot = spots["nUMI"].to_numpy(float)
    X = sp.diags(np.median(tot) / tot) @ M
    X = sp.csr_matrix(X)
    X.data = np.log1p(X.data)
    ad = anndata.AnnData(X=X, obs=pd.DataFrame(index=spots["barcode"].astype(str).to_numpy()), var=pd.DataFrame(index=genes))
    ad.obsm["spatial"] = spots[["x_um", "y_um"]].to_numpy(float)
    ad.obs["niche"] = spots["niche"].astype(str).to_numpy()
    return ad


def perm_onehots(clusterid, celltypes, n_perm, seed):
    # exactly the same permutation sequence as COMMOT summarize_cluster: every call of cluster_communication runs np.random.seed(seed)
    # and then np.random.permutation(clusterid) repeatedly; the permutation sequence is therefore identical for every pair and can be generated in advance.
    rng_state = np.random.get_state()
    np.random.seed(seed)
    out = []
    for _ in range(n_perm):
        cp = np.random.permutation(clusterid)
        out.append(onehot(cp, celltypes))
    np.random.set_state(rng_state)
    return out


def onehot(labels, celltypes):
    C = np.zeros((len(labels), len(celltypes)))
    for j, t in enumerate(celltypes):
        C[labels == t, j] = 1.0
    return sp.csr_matrix(C)


def cluster_scores(S, C):
    # COMMOT: X_cluster[i, j] = S[idx_i, :][:, idx_j].mean(), i.e. the mean over the type-pair block (zeros included)
    n = np.asarray(C.sum(axis=0)).ravel()
    tot = (C.T @ S @ C).toarray()
    return tot / np.outer(n, n)


def clear_commot(b):
    for kk in [k for k in list(b.obsp.keys()) if k.startswith("commot")]:
        del b.obsp[kk]
    for kk in [k for k in list(b.uns.keys()) if k.startswith("commot")]:
        del b.uns[kk]
    for kk in [k for k in list(b.obsm.keys()) if k.startswith("commot")]:
        del b.obsm[kk]


def single_pair(ct, b, lig, rec, dis_thr):
    """Run COMMOT with a database holding a single pair; return the spot x spot communication matrix (senders in rows, receivers in columns)."""
    df = pd.DataFrame({0: [lig], 1: [rec], 2: [lig + "|" + rec]})
    ct.tl.spatial_communication(b, database_name="db", df_ligrec=df, dis_thr=dis_thr, heteromeric=False, pathway_sum=False)
    key = "commot-db-" + lig + "-" + rec
    S = b.obsp[key].tocsr() if key in b.obsp else sp.csr_matrix((b.n_obs, b.n_obs))
    return S, key


def collective_check(a, sec):
    """Compare single-pair runs with a joint run of all real pairs (one section): Spearman correlation of the signal each spot receives, and the ratio of totals.
    Also checks that single-pair runs with a precomputed distance matrix on a reused object agree value for value with tutorial-style runs (object copied, no stored distances)."""
    import commot as ct
    from scipy.spatial import distance_matrix
    pu = pd.read_csv(os.path.join(a["in_dir"], "pairs_unique.csv"))
    es = pd.read_csv(os.path.join(a["in_dir"], "edge_sets.csv"))
    real = pu[pu["pair_id"].isin(es.loc[es["set"] == 0, "pair_id"])].reset_index(drop=True)
    ad = load_section(os.path.join(a["in_dir"], sec))
    col = ad.copy()
    df = pd.DataFrame({0: real["lig"].to_numpy(), 1: real["rec"].to_numpy(), 2: real["pair_id"].to_numpy()})
    ct.tl.spatial_communication(col, database_name="db", df_ligrec=df, dis_thr=a["dis_thr"], heteromeric=False, pathway_sum=False)
    fast = ad.copy()
    fast.obsp["spatial_distance"] = distance_matrix(fast.obsm["spatial"], fast.obsm["spatial"])
    rows = []
    for i, r in real.iterrows():
        S1, key = single_pair(ct, fast, r["lig"], r["rec"], a["dis_thr"])
        clear_commot(fast)
        if i < 3:
            S2, _ = single_pair(ct, ad.copy(), r["lig"], r["rec"], a["dis_thr"])
            if not np.allclose(S1.toarray(), S2.toarray(), rtol=1e-10, atol=1e-14):
                raise RuntimeError(f"{r['pair_id']}：预存距离矩阵的单配对运行与教程式运行不一致")
        S0 = col.obsp[key].tocsr() if key in col.obsp else sp.csr_matrix((ad.n_obs, ad.n_obs))
        v0 = np.asarray(S0.sum(axis=0)).ravel()
        v1 = np.asarray(S1.sum(axis=0)).ravel()
        rho = spearmanr(v0, v1).correlation if v0.std() > 0 and v1.std() > 0 else np.nan
        rows.append(dict(section=sec, pair_id=r["pair_id"], rho_received=rho, total_joint=v0.sum(), total_single=v1.sum()))
    return pd.DataFrame(rows)


def run_section(args):
    sec, a = args
    sec_dir = os.path.join(a["in_dir"], sec)
    out_csv = os.path.join(a["out_dir"], sec + ".csv")
    done = os.path.join(a["out_dir"], sec + ".done")
    if os.path.exists(done) and open(done, encoding="utf-8").read().strip() == a["settings"]:
        return sec, "skip", 0.0
    t0 = time.time()
    import commot as ct
    pu = pd.read_csv(os.path.join(a["in_dir"], "pairs_unique.csv"))
    es = pd.read_csv(os.path.join(a["in_dir"], "edge_sets.csv"))
    ad = load_section(sec_dir)
    clusterid = np.array(ad.obs["niche"], str)
    celltypes = sorted(set(clusterid))
    C = onehot(clusterid, celltypes)
    Cp = perm_onehots(clusterid, celltypes, a["nperm"], a["seed"])
    gidx = {g: i for i, g in enumerate(ad.var_names)}
    Xc = ad.X.tocsc()
    recv = {}     # pair_id -> signal each spot receives from each niche (types x spots)
    score = {}
    pval = {}
    checked = 0
    # compute the distance matrix once: COMMOT uses obsp['spatial_distance'] directly when present (otherwise every call recomputes the same matrix from obsm['spatial'])
    from scipy.spatial import distance_matrix
    ad.obsp["spatial_distance"] = distance_matrix(ad.obsm["spatial"], ad.obsm["spatial"])
    for _, r in pu.iterrows():
        b = ad   # each call only adds/overwrites commot-* results, which are deleted after use; data are not copied
        S, key = single_pair(ct, b, r["lig"], r["rec"], a["dis_thr"])
        obs = cluster_scores(S, C)
        cnt = np.zeros_like(obs)
        for P in Cp:
            cnt += cluster_scores(S, P) >= obs
        p = cnt / a["nperm"]
        if checked < a["n_check"] and key in b.obsp:
            # internal check: value-for-value agreement with COMMOT's own cluster_communication
            ct.tl.cluster_communication(b, database_name="db", lr_pair=(r["lig"], r["rec"]), clustering="niche",
                                        n_permutations=a["nperm"], random_seed=a["seed"])
            ref = b.uns["commot_cluster-niche-db-" + r["lig"] + "-" + r["rec"]]
            m_ref = ref["communication_matrix"].loc[celltypes, celltypes].to_numpy()
            p_ref = ref["communication_pvalue"].loc[celltypes, celltypes].to_numpy()
            if not (np.allclose(m_ref, obs, rtol=1e-10, atol=1e-14) and np.array_equal(p_ref, p)):
                raise RuntimeError(f"{sec}: {r['pair_id']} 的类型对汇总与 COMMOT cluster_communication 不一致")
            checked += 1
        score[r["pair_id"]] = obs
        pval[r["pair_id"]] = p
        recv[r["pair_id"]] = (C.T @ S).toarray()        # types x spots: signal each spot receives from each niche
        clear_commot(b)
    rows = []
    tix = {t: i for i, t in enumerate(celltypes)}
    for e, d in es.groupby("edge", sort=False):
        k, rr = d["sender"].iloc[0], d["receiver"].iloc[0]
        if k not in tix or rr not in tix:
            continue
        jr = np.where(clusterid == rr)[0]
        d = d.sort_values("set")
        v0 = recv[d["pair_id"].iloc[0]][tix[k], jr]
        for _, x in d.iterrows():
            v = recv[x["pair_id"]][tix[k], jr]
            rec_expr = np.asarray(Xc[jr, gidx[x["rec"]]].todense()).ravel()
            ok = len(jr) >= 10
            rho_real = spearmanr(v0, v).correlation if ok and x["set"] > 0 and v0.std() > 0 and v.std() > 0 else np.nan
            rho_rec = spearmanr(v, rec_expr).correlation if ok and v.std() > 0 and rec_expr.std() > 0 else np.nan
            rows.append(dict(section=sec, edge=e, sender=k, receiver=rr, set=int(x["set"]), dtype=x["dtype"], pair_id=x["pair_id"],
                             score=score[x["pair_id"]][tix[k], tix[rr]], pval=pval[x["pair_id"]][tix[k], tix[rr]],
                             rho_vs_real=rho_real, rho_receptor=rho_rec, n_recv=len(jr), n_recv_signal=int((v > 0).sum())))
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    with open(done, "w", encoding="utf-8") as f:
        f.write(a["settings"])
    return sec, "done", time.time() - t0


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
    ap.add_argument("--sections", default="")
    ap.add_argument("--collective_check", default="", help="只做单配对与集体运行的比较，参数为切片名")
    a = vars(ap.parse_args())
    os.makedirs(a["out_dir"], exist_ok=True)
    import commot, ot, scanpy, anndata
    log(a["log"], "Python " + sys.version.split()[0] + "；commot " + getattr(commot, "__version__", "0.0.3") + "；POT " + ot.__version__ +
        "；scanpy " + scanpy.__version__ + "；anndata " + anndata.__version__ + "；numpy " + np.__version__ + "；pandas " + pd.__version__)
    if a["collective_check"]:
        t0 = time.time()
        res = collective_check(a, a["collective_check"])
        res.to_csv(os.path.join(a["out_dir"], "collective_check.csv"), index=False)
        ok = res["rho_received"].dropna()
        log(a["log"], f"单配对 vs 集体运行（{a['collective_check']}，{len(res)} 个真实配对，{len(ok)} 个有信号）：接收信号 Spearman ρ 最小 "
            f"{ok.min():.4f}、中位数 {ok.median():.4f}；总量之比（集体 / 单配对）中位数 "
            f"{(res['total_joint'] / res['total_single']).median():.3f}；预存距离矩阵的运行与教程式运行逐值一致；用时 {(time.time() - t0) / 60:.1f} 分钟")
        return
    secs = pd.read_csv(os.path.join(a["in_dir"], "sections.csv"))["section"].astype(str).tolist()
    if a["sections"]:
        secs = [s for s in secs if s in a["sections"].split(",")]
    log(a["log"], f"切片 {len(secs)} 张；并行进程 {a['workers']}；dis_thr = {a['dis_thr']} µm；置换 {a['nperm']} 次")
    jobs = [(s, a) for s in secs]
    n_fail = 0
    if a["workers"] > 1:
        with mp.Pool(a["workers"]) as pool:
            for res in pool.imap_unordered(safe_run, jobs):
                n_fail += report(a, res)
    else:
        for j in jobs:
            n_fail += report(a, safe_run(j))
    if n_fail:
        log(a["log"], f"[错误] {n_fail} 张切片失败，见上方报错")
        sys.exit(1)
    log(a["log"], "全部切片完成")


def safe_run(job):
    try:
        return run_section(job)
    except Exception:
        return job[0], "error:\n" + traceback.format_exc(), 0.0


def report(a, res):
    sec, status, secs_used = res
    if status.startswith("error"):
        log(a["log"], f"  [错误] {sec}：{status}")
        return 1
    log(a["log"], f"  {sec}：{'已完成（缓存）' if status == 'skip' else '完成'}，用时 {secs_used / 60:.1f} 分钟")
    return 0


if __name__ == "__main__":
    mp.freeze_support()
    main()
