import csv, collections, numpy as np
rows = [r for r in csv.DictReader(open("data/candidates.csv")) if r["in_domain"] == "1"]
para = [r for r in rows if r["pattern"] in ("para", "alpha,alpha", "para-like")]
meta = [r for r in rows if r["pattern"] == "meta"]
print("para n=", len(para), "mean pred lmax=", round(np.mean([float(r["pred_lmax_nm"]) for r in para]), 1))
print("meta n=", len(meta), "mean pred lmax=", round(np.mean([float(r["pred_lmax_nm"]) for r in meta]), 1))
key = collections.defaultdict(dict)
for r in rows:
    k = (r["core"], r["donor"], r["acceptor"], r["linker"])
    key[k][r["pattern"]] = float(r["pred_lmax_nm"])
pairs = [(k, v) for k, v in key.items() if "para" in v and "meta" in v]
if pairs:
    diffs = [v["para"] - v["meta"] for k, v in pairs]
    print("matched para/meta pairs:", len(pairs),
          "mean (para-meta) shift=", round(np.mean(diffs), 1), "nm; positive in",
          sum(1 for d in diffs if d > 0), "/", len(pairs))
else:
    print("no matched para/meta pairs (core+donor+acceptor+linker identical)")
# per-core para vs meta means
for core in sorted(set(r["core"] for r in rows)):
    p = [float(r["pred_lmax_nm"]) for r in rows if r["core"] == core and r["pattern"] in ("para", "alpha,alpha", "para-like")]
    m = [float(r["pred_lmax_nm"]) for r in rows if r["core"] == core and r["pattern"] == "meta"]
    if p and m:
        print(f"  {core}: para mean {np.mean(p):.0f} nm (n={len(p)}) vs meta mean {np.mean(m):.0f} nm (n={len(m)}) -> para-redshift {np.mean(p)-np.mean(m):+.0f} nm")
