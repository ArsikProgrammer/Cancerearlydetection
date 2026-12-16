from src.run_demo import render_demo_html

METRICS = {
    "n_case": 35, "n_ctrl": 46, "n_other": 149, "n_early": 30,
    "auc": 0.93, "auc_ci": [0.863, 0.98],
    "auc_early_vs_ctrl": 0.929, "auc_early_ci": [0.85, 0.98],
    "adjusted_coef": 1.2, "adjusted_p": 0.001,
    "covariates_used": ["neutrophil", "platelet", "erythroid", "inflammation"],
    "n_loci_fdr05": 7, "n_loci_fdr10": 9,
    "control_te_auc": {"HERV-W": 0.51, "HERV-H": 0.53, "Alu": 0.49},
    "mapping": {"median_multi_fraction": 0.2, "min_total_mapped": 8.0e6},
    "verdict": {"verdict": "green", "modifier": "lung_enriched",
                "reasons": ["все условия зелёного уровня выполнены"]},
}

THRESHOLDS = {
    "green": {"auc_min": 0.75, "auc_ci_lower_min": 0.65, "adjusted_pval_max": 0.05,
              "significant_loci_min": 2, "significant_loci_fdr_max": 0.05},
    "yellow": {"auc_min": 0.65},
    "red": {"auc_max": 0.65, "significant_loci_fdr_max": 0.1},
    "specificity_modifier": {"pan_cancer_auc_max": 0.5, "pan_cancer_auc_eps": 0.05},
}


def _data():
    return {
        "metrics": METRICS,
        "thresholds": THRESHOLDS,
        "roc_primary": {"fpr": [0.0, 0.1, 1.0], "tpr": [0.0, 0.8, 1.0]},
        "roc_early": {"fpr": [0.0, 0.2, 1.0], "tpr": [0.0, 0.7, 1.0]},
        "loci": [{"name": "HML2_locus_01", "fdr": 0.001},
                 {"name": "HML2_locus_02", "fdr": 0.2}],
    }


def test_render_demo_html_smoke():
    html = render_demo_html(_data())
    assert "ЗЕЛЁНЫЙ" in html
    assert "HERV-K" in html
    assert html.count("<svg") == 3
    assert "0.930" in html
    assert "GSE174302" in html


def test_render_demo_html_handles_missing_early_auc():
    data = _data()
    data["metrics"] = dict(METRICS, auc_early_vs_ctrl=None, auc_early_ci=None)
    html = render_demo_html(data)
    assert "—" in html
