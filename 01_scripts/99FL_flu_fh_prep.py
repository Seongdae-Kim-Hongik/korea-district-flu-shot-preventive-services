# Prepares the outcome (age-sex standardised influenza vaccination coverage), its standard error and logit variance; replaces Jeju/Seogwipo with the city totals of the original KOSIS table.
import os, json, sqlite3, unicodedata
import numpy as np, pandas as pd
NFC = lambda s: unicodedata.normalize("NFC", str(s))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.normpath(os.path.join(HERE, ".."))
DB = os.environ["ST_GPT_DB"]
RAW = os.environ["ST_FLU_RAW"]
Y = list(range(2011, 2025)); K = "kchs__DT_INFLUENZA__"
c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
d = pd.read_sql(f'select year, fbd_region, population, "{K}SR" SR, "{K}SR_SE" SR_SE, "{K}N" N, "{K}CR" CR, "{K}CR_SE" CR_SE from region_year where year between 2011 and 2024', c); c.close()
d["fbd_region"] = d.fbd_region.map(NFC)
assert len(d) == 229 * 14 and not d.duplicated(["year", "fbd_region"]).any() and d[["SR", "SR_SE", "N", "CR", "CR_SE"]].notna().all().all()
assert (d.fbd_region == NFC("세종시세종시")).sum() == 14
raw = json.load(open(RAW)); R = {}
for r in raw:
    try: R[(r["C1"], int(r["PRD_DE"]), r["ITM_ID"])] = float(r["DT"])
    except ValueError: pass

JJ = {NFC("제주도제주시"): "01600A", NFC("제주도서귀포시"): "01600"}
for y in Y:
    s_raw = {round(v, 1) for (c1, yy, it), v in R.items() if yy == y and it == "SR"}
    sq = d[(d.year == y) & ~d.fbd_region.isin(list(JJ))]
    nm = int((~sq.SR.round(1).isin(s_raw)).sum()); assert nm == 0, (y, nm)
jrows = []
for reg, code in JJ.items():
    for y in Y:
        m = (d.year == y) & (d.fbd_region == reg); assert m.sum() == 1
        new = {it: R[(code, y, it)] for it in ["N", "SR", "SR_SE", "CR", "CR_SE"]}
        jrows.append(dict(year=y, fbd_region=reg, kchs_code=code, **{f"{k}_sqlite": float(d.loc[m, k].iloc[0]) for k in new}, **{f"{k}_official": v for k, v in new.items()}))
        for k, v in new.items(): d.loc[m, k] = v
d["jeju_official_subtotal"] = d.fbd_region.isin(list(JJ)).astype(int)
JP = os.path.join(ROOT, "04_analysis", "FLU", "gate", "tables"); os.makedirs(JP, exist_ok=True)
pd.DataFrame(jrows).to_csv(os.path.join(JP, "G_JEJU_subtotal_corrections.csv"), index=False, encoding="utf-8-sig"); print("[99FL] Jeju/Seogwipo city-total corrections", len(jrows), "cells (official SE)")
assert (d.SR > 0).all() and (d.SR < 100).all() and (d.SR_SE > 0).all() and (d.CR_SE > 0).all()
d["SE_used"] = d.SR_SE.clip(lower=0.05); d["CRSE_used"] = d.CR_SE.clip(lower=0.05)
p = d.SR / 100; d["y_logit"] = np.log(p / (1 - p)); d["v_logit"] = (d.SE_used / 100) ** 2 / (p * (1 - p)) ** 2
pc = d.CR / 100; d["y_logit_cr"] = np.log(pc / (1 - pc)); d["v_logit_cr"] = (d.CRSE_used / 100) ** 2 / (pc * (1 - pc)) ** 2
d["n_eff"] = np.maximum(np.round(p * (1 - p) / (d.SE_used / 100) ** 2), 10); d["y_eff"] = np.round(p * d.n_eff)
rel = 1 - d.v_logit / d.groupby("year").y_logit.transform("var")
print(f"[99FL] rows {len(d)} · SR {d.SR.min():.1f}-{d.SR.max():.1f} | N median {d.N.median():.0f} | n_eff median {d.n_eff.median():.0f} | reliability median {rel.median():.2f}")
print("[99FL] mean SR by year", d.groupby("year").SR.mean().round(2).to_dict())
pv = d.pivot(index="fbd_region", columns="year", values="SR")
print("[99FL] rank correlation (adjacent years) " + " ".join(f"{y}-{y+1} {pv[y].corr(pv[y+1], method='spearman'):.3f}" for y in Y[:-1]))
fp = os.path.join(ROOT, "02_panel", "FLU_fh_outcomes.csv"); d.to_csv(fp, index=False, encoding="utf-8-sig"); print("[99FL] saved", fp, d.shape)
