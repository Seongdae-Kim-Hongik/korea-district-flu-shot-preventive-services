# Writes the prespecified covariate sets, expected directions and robustness rule (fixed before fitting).
import os, json, hashlib, sys
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); POOL = "EXT_canonical_pool_FLU.csv"
X = lambda v: "ext__" + v
FORCED = ["urban_population_share", "physicians_per_1000", "sex_ratio", "fiscal_independence", "pop80_share"]
NEG = ["hit_and_run_rate", "traffic_culture_index", "fires_per_10000"]
PA = ["walking_rate", "moderate_pa_rate", "public_sport_fac_per100k", "village_sport_fac_per100k"]
HYP = {
 "walking_rate": ("+ (behaviour clustering: walking)", "Walking practice rate (SR %)", "Walking practice rate"),
 "moderate_pa_rate": ("+ (behaviour clustering: moderate activity)", "Moderate-or-higher physical activity rate (SR %)", "Moderate-or-higher physical activity rate"),
 "public_sport_fac_per100k": ("+ (health-promoting environment; weak prior evidence)", "Public sports facilities per 100k", "Public sports facilities per 100k"),
 "village_sport_fac_per100k": ("+/- (sports environment or rural marker)", "Village sports facilities per 100k", "Village sports facilities per 100k"),
 "phc_use_rate": ("+ (delivery channel: public health centre use)", "Public health centre use rate (%)", "Public health centre use rate"),
 "clinics_per100k": ("+ (delivery channel: clinic density)", "Clinics per 100k", "Clinics per 100k"),
 "screening_uptake": ("+ (preventive service use)", "Health screening uptake (%)", "Health screening uptake"),
 "tertiary_educated_share": ("+/- (education gradient vs free-eligibility composition)", "Tertiary-educated share (%)", "Tertiary-educated share"),
 "basic_livelihood_rate": ("+/- (deprivation: access barriers vs local free-eligibility)", "Basic-livelihood security recipient rate (%)", "Basic-livelihood recipient rate"),
 "regular_employee_share": ("+ (regular employment)", "Regular-employee share of wage workers (%)", "Regular-employee share"),
 "smoking_rate": ("- (risk behaviour: smoking)", "Current smoking rate (SR %)", "Current smoking rate"),
 "high_risk_drinking": ("- (risk behaviour: high-risk drinking)", "High-risk drinking rate (SR %)", "High-risk drinking rate"),
 "living_alone_elderly": ("- (older single-person households)", "Older single-person households (%)", "Older single-person households"),
}
SENS = {"good_srh_rate": ("+/- (good self-rated health; sensitivity only)", "Good self-rated health (%)", "Good self-rated health"),
        "employment_rate": ("+ (employment rate; sensitivity only)", "Employment rate (%)", "Employment rate")}

def build(ver):
    hyp = HYP if ver == "v1" else {k: v for k, v in HYP.items() if k not in PA}
    if ver == "v1":
        sets = {"S1_narrative_full": [X(v) for v in hyp],
                "S2_sport_activity": [X(v) for v in PA],
                "S3_delivery_access": [X(v) for v in ["phc_use_rate", "clinics_per100k", "screening_uptake"]],
                "S4_ses_household": [X(v) for v in ["tertiary_educated_share", "basic_livelihood_rate", "regular_employee_share", "living_alone_elderly"]],
                "S5_behaviour_cluster": [X(v) for v in ["walking_rate", "moderate_pa_rate", "smoking_rate", "high_risk_drinking"]],
                "S6_core": [X(v) for v in ["phc_use_rate", "clinics_per100k", "screening_uptake", "regular_employee_share", "walking_rate", "public_sport_fac_per100k"]],
                "REF_forced_only": []}
    else:
        sets = {"S1_narrative_full": [X(v) for v in hyp],
                "S2_delivery_access": [X(v) for v in ["phc_use_rate", "clinics_per100k", "screening_uptake"]],
                "S3_ses_household": [X(v) for v in ["tertiary_educated_share", "basic_livelihood_rate", "regular_employee_share", "living_alone_elderly"]],
                "S4_risk_behaviour": [X(v) for v in ["smoking_rate", "high_risk_drinking"]],
                "S5_core": [X(v) for v in ["phc_use_rate", "clinics_per100k", "screening_uptake", "regular_employee_share"]],
                "REF_forced_only": []}
    allv = FORCED + list(HYP) + list(SENS) + NEG
    S = {"tag": "FLU", "outcome_column": X("flu_SR"),
     "outcome_label_en": "Influenza vaccination in the past year, adults aged 19+ (KCHS; age-sex standardised rate)",
     "disease_en": "Adult influenza vaccination (self-reported, past 12 months)", "disease_ko": "Adult influenza vaccination",
     "fixed_on": "Fixed before any model was fitted (v1 and v2 sets fixed together)",
     "likelihood_design": "Fay-Herriot gaussian on logit(SR/100) with known sampling variance (81fh_flu.R); covariate standardisation and VIF from 80; cases column = SR; 2011-2024",
     "version": ver, "forced": [X(v) for v in FORCED], "negative_controls": [X(v) for v in NEG], "sets": sets,
     "sensitivity_only_extra": [X(v) for v in SENS],
     "expected_direction": {X(k): v[0] for k, v in {**HYP, **SENS}.items()},
     "extra_columns": {X(v): [POOL, v] for v in allv + ["flu_SR"]},
     "rules": {"credible": "95% CrI excludes 1", "vif_drop": 10, "multiverse_specs": 200, "effect_scale": "per 1 SD (OR of influenza vaccination prevalence)",
       "main_set": "S1_narrative_full", "vif_action": "drop", "main_set_note": "Main model = S1_narrative_full + forced; candidates with VIF > 10 removed iteratively before fitting; stop if a forced control keeps VIF > 10",
       "windows": {"W1_2011-15": [2011, 2015], "W2_2016-19": [2016, 2019], "W3_2020-24": [2020, 2024]}, "covid_post_from": 2020,
       "robust": "multiverse credible >=75% and same sign >=95%, retained under KH II/IV, negative controls", "years": [2011, 2024],
       "v1_v2_rule": "v1 if any of walking, moderate_pa, public or village facilities is credible in the v1 main model; otherwise v2"},
     "population_override": [],
     "graph": "593-edge contact graph, ST_GRAPH=04_analysis/FLU/graph_593.graph",
     "note": "Adult influenza vaccination (KCHS DT_INFLUENZA, 2011-2024, aged 19+, past 12 months). National rise in 2020-21 and fall in 2022 absorbed by the RW1 year term; S19 period checks. Public health centre use rose nationally in 2020-22; S51 excludes 2020-22. Jeju/Seogwipo replaced with city totals (official SE)."}
    return S

for ver, suf in [("v1", "std3"), ("v2", "std3_v2")]:
    S = build(ver); json.dump(S, open(os.path.join(HERE, f"sets_FLU_{suf}.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    hyp = HYP if ver == "v1" else {k: v for k, v in HYP.items() if k not in PA}
    rows = [dict(variable_key=X(k), label_en=v[1], label_ko=v[2], expected_direction=v[0], role=("hypothesis" if k in hyp else "sensitivity_only")) for k, v in {**hyp, **SENS}.items()]
    pd.DataFrame(rows).to_csv(os.path.join(HERE, f"hypothesis_table_FLU_{suf}.csv"), index=False, encoding="utf-8-sig")
fs = ["sets_FLU_std3.json", "sets_FLU_std3_v2.json", "hypothesis_table_FLU_std3.csv", "hypothesis_table_FLU_std3_v2.csv"]
h = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in fs}
open(os.path.join(HERE, "00_FLU_sets_sha256_prefit.txt"), "w").write("\n".join(f"{k} {v}" for k, v in h.items()) + "\n"); print(h)
