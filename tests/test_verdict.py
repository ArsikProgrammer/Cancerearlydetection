import yaml

from src.analysis.verdict import evaluate_verdict

THRESHOLDS = {
    "green": {"auc_min": 0.75, "auc_ci_lower_min": 0.65, "adjusted_pval_max": 0.05,
              "significant_loci_min": 2, "significant_loci_fdr_max": 0.05},
    "yellow": {"auc_min": 0.65},
    "red": {"auc_max": 0.65, "significant_loci_fdr_max": 0.1},
    "specificity_modifier": {"pan_cancer_auc_max": 0.5, "pan_cancer_auc_eps": 0.05},
}


def base_metrics(**kw):
    m = {"auc": 0.85, "auc_ci_low": 0.72, "adjusted_p": 0.01, "n_loci_fdr05": 3,
         "n_loci_fdr10": 5, "auc_case_vs_other": 0.7}
    m.update(kw)
    return m


def test_green():
    v = evaluate_verdict(base_metrics(), THRESHOLDS)
    assert v["verdict"] == "green"
    assert v["modifier"] == "lung_enriched"


def test_red_when_no_signal_and_no_loci():
    v = evaluate_verdict(base_metrics(auc=0.55, auc_ci_low=0.42, adjusted_p=0.6,
                                      n_loci_fdr05=0, n_loci_fdr10=0), THRESHOLDS)
    assert v["verdict"] == "red"


def test_yellow_when_effect_lost_after_adjustment():
    v = evaluate_verdict(base_metrics(adjusted_p=0.2), THRESHOLDS)
    assert v["verdict"] == "yellow"


def test_yellow_when_low_auc_but_loci_exist():
    v = evaluate_verdict(base_metrics(auc=0.6, auc_ci_low=0.5, n_loci_fdr05=0,
                                      n_loci_fdr10=2), THRESHOLDS)
    assert v["verdict"] == "yellow"


def test_pan_cancer_modifier():
    v = evaluate_verdict(base_metrics(auc=0.8, auc_case_vs_other=0.5), THRESHOLDS)
    assert v["verdict"] == "green"
    assert v["modifier"] == "pan_cancer"


def test_preregistration_yaml_matches_code_thresholds():
    from pathlib import Path
    repo = Path(__file__).resolve().parents[1]
    with open(repo / "config" / "preregistration.yaml", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    assert cfg["verdict"]["green"]["auc_min"] == THRESHOLDS["green"]["auc_min"]
    assert cfg["verdict"]["red"]["auc_max"] == THRESHOLDS["red"]["auc_max"]
    assert (cfg["verdict"]["green"]["significant_loci_fdr_max"]
            == THRESHOLDS["green"]["significant_loci_fdr_max"])
    assert (cfg["verdict"]["specificity_modifier"]["pan_cancer_auc_eps"]
            == THRESHOLDS["specificity_modifier"]["pan_cancer_auc_eps"])
