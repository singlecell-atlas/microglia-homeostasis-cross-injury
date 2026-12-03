"""discovery_s4 shared helpers: verbatim copies of the D80 meta-analysis functions (discovery_s3_comparators/03_category.py,
which runs on import and so cannot be imported), plus the D80 laboratory/test map. No statistical change."""
import os  # GLIA_* path variables (publication export)
import numpy as np
from scipy import stats

P = os.environ.get("GLIA_REPO_ROOT", ".")


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); n = len(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def dl(y, se):
    """DL random effects + Hartung-Knapp (same as discovery_s2_programs/02_meta.py)."""
    y = np.asarray(y, float); se = np.asarray(se, float)
    w = 1 / se**2; k = len(y); mu_f = np.sum(w * y) / np.sum(w); Q = np.sum(w * (y - mu_f)**2)
    tau2 = max(0, (Q - (k - 1)) / (np.sum(w) - np.sum(w**2) / np.sum(w))) if k > 1 else 0
    ws = 1 / (se**2 + tau2); mu = np.sum(ws * y) / np.sum(ws)
    if k > 1:
        hk = max(np.sqrt(np.sum(ws * (y - mu)**2) / ((k - 1) * np.sum(ws))), 1e-12); tq = stats.t.ppf(.975, k - 1)
        return mu, mu - tq * hk, mu + tq * hk, 2 * stats.t.sf(abs(mu / hk), k - 1)
    return mu, np.nan, np.nan, np.nan


def metareg(y, se, x):
    """Random-effects meta-regression y ~ 1 + x; tau2 by the method of moments (DL extension); HK SE with k-2 df."""
    y = np.asarray(y, float); se = np.asarray(se, float); x = np.asarray(x, float)
    k = len(y); X = np.column_stack([np.ones(k), x]); v = se**2; W = np.diag(1 / v)
    if k < 4 or len(set(x)) < 2: return dict(delta=np.nan, d_lo=np.nan, d_hi=np.nan, d_p=np.nan, tau2=np.nan)
    XtWXi = np.linalg.inv(X.T @ W @ X); b = XtWXi @ X.T @ W @ y; QE = float((y - X @ b) @ W @ (y - X @ b))
    Pm = W - W @ X @ XtWXi @ X.T @ W; tau2 = max(0.0, (QE - (k - 2)) / np.trace(Pm))
    Ws = np.diag(1 / (v + tau2)); Vi = np.linalg.inv(X.T @ Ws @ X); bs = Vi @ X.T @ Ws @ y
    q = float((y - X @ bs) @ Ws @ (y - X @ bs)) / (k - 2); se_d = np.sqrt(max(q, 1e-12) * Vi[1, 1]); tq = stats.t.ppf(.975, k - 2)
    return dict(delta=bs[1], d_lo=bs[1] - tq * se_d, d_hi=bs[1] + tq * se_d, d_p=2 * stats.t.sf(abs(bs[1] / se_d), k - 2), tau2=tau2)


def two_group(a, b):
    """mean(a) - mean(b), pooled-variance SE, df = n-2 (the animal is the unit)."""
    a = np.asarray(a, float); b = np.asarray(b, float); a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    na, nb = len(a), len(b)
    if na < 2 or nb < 2: return np.nan, np.nan, np.nan
    s2 = (((a - a.mean())**2).sum() + ((b - b.mean())**2).sum()) / (na + nb - 2)
    return a.mean() - b.mean(), np.sqrt(s2 * (1 / na + 1 / nb)), na + nb - 2


def one_sample(a):
    a = np.asarray(a, float); a = a[np.isfinite(a)]
    if len(a) < 2: return np.nan, np.nan, np.nan
    return a.mean(), a.std(ddof=1) / np.sqrt(len(a)), len(a) - 1


def ci(est, se, df):
    if not np.isfinite(se) or df < 1: return np.nan, np.nan
    t = stats.t.ppf(.975, df); return est - t * se, est + t * se


# D80 primary laboratory tests: lab -> (category, study, sample filter description)
LABS = {
    "Jha_Pitt": ("TBI", "GSE269748", "assay_sc"), "Ji_Petretto": ("TBI", "GSE277487", "assay_sn"),
    "Dietrich_Miami": ("TBI", "GSE290150", "assay_sc"), "Yang_UCLA": ("TBI", "GSE180862", "assay_sc"),
    "Hao": ("Ischaemia", "GSE174574", "assay_sc"), "Lv": ("Ischaemia", "GSE245386", "assay_sc"),
    "Dong": ("Ischaemia", "GSE332910", "assay_sn"), "ZhangW": ("Ischaemia", "GSE349751", "assay_sc"),
    "LiP": ("Ischaemia", "GSE319066", "assay_sc"), "Ninkovic": ("StabWound", "GSE226207", "assay_sc"),
}
