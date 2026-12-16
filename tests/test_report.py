from src.report import render_report
from src.analysis.verdict import evaluate_verdict

THRESHOLDS = {
    "green": {"auc_min": 0.75, "auc_ci_lower_min": 0.65, "adjusted_pval_max": 0.05,
              "significant_loci_min": 2, "significant_loci_fdr_max": 0.05},
    "yellow": {"auc_min": 0.65},
    "red": {"auc_max": 0.65, "significant_loci_fdr_max": 0.1},
    "specificity_modifier": {"pan_cancer_auc_max": 0.5, "pan_cancer_auc_eps": 0.05},
}


def test_report_renders_verdict():
    metrics = {"auc": 0.85, "auc_ci_low": 0.72, "adjusted_p": 0.01, "n_loci_fdr05": 3,
               "n_loci_fdr10": 5, "auc_case_vs_other": 0.7}
    verdict = evaluate_verdict(metrics, THRESHOLDS)
    results = {
        "n_case": 35, "n_ctrl": 46,
        "auc": 0.85, "auc_ci": (0.72, 0.94),
        "adjusted_coef": 1.1, "adjusted_p": 0.01,
        "covariates_used": ["нейтрофилы", "тромбоциты"],
        "n_loci_fdr05": 3, "top_loci": [("HML2_locus_01", 0.001)],
        "auc_case_vs_other": 0.7, "auc_other_vs_ctrl": 0.55,
        "control_te_auc": {"HERV-W": 0.51, "Alu": 0.52},
        "verdict": verdict, "notes": ["тест"],
    }
    text = render_report(results)
    assert "ЗЕЛЁНЫЙ" in text
    assert "0.850" in text
    assert "HML2_locus_01" in text
