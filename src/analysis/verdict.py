"""Вердикт Г/Ж/К по предрегистрированным порогам (config/preregistration.yaml).

Все уровни значимости берутся из thresholds — в коде захардкоженных порогов нет.
"""

def evaluate_verdict(metrics: dict, thresholds: dict) -> dict:
    """metrics (все значения — уже посчитаны на реальных данных):
        auc                 — AUC(HERV-K семейство, LC vs HD)
        auc_ci_low          — нижняя граница 95% CI
        adjusted_p          — p коэффициента HERV-K после поправки на конфаундеры
        n_loci_fdr05        — число локусов с FDR < green.significant_loci_fdr_max
        n_loci_fdr10        — число локусов с FDR < red.significant_loci_fdr_max
        auc_case_vs_other   — AUC(LC vs другие раки), None если не считался

    thresholds: секция verdict из preregistration.yaml.
    Возвращает dict: verdict, modifier, reasons.
    """
    g, r = thresholds["green"], thresholds["red"]
    spec = thresholds["specificity_modifier"]
    auc = float(metrics["auc"])
    reasons = []

    is_green = (
        auc >= g["auc_min"]
        and float(metrics["auc_ci_low"]) > g["auc_ci_lower_min"]
        and float(metrics["adjusted_p"]) < g["adjusted_pval_max"]
        and int(metrics["n_loci_fdr05"]) >= g["significant_loci_min"]
    )
    if is_green:
        verdict = "green"
        reasons.append("все условия зелёного уровня выполнены")
    elif auc < r["auc_max"] and int(metrics["n_loci_fdr10"]) == 0:
        verdict = "red"
        reasons.append(f"AUC {auc:.3f} < {r['auc_max']} и нет локусов "
                       f"с FDR < {r['significant_loci_fdr_max']}")
    else:
        verdict = "yellow"
        if auc < g["auc_min"]:
            reasons.append(f"AUC {auc:.3f} ниже зелёного порога {g['auc_min']}")
        if float(metrics["adjusted_p"]) > g["adjusted_pval_max"]:
            reasons.append("эффект теряется после поправки на конфаундеры")
        if int(metrics["n_loci_fdr05"]) < g["significant_loci_min"]:
            reasons.append(f"локусов с FDR < {g['significant_loci_fdr_max']} "
                           f"меньше {g['significant_loci_min']}")
        if not reasons:
            reasons.append("условия зелёного уровня выполнены не полностью")

    modifier = "lung_specific_or_unclear"
    auc_other = metrics.get("auc_case_vs_other")
    if auc_other is not None:
        if float(auc_other) <= spec["pan_cancer_auc_max"] + spec["pan_cancer_auc_eps"]:
            modifier = "pan_cancer"
            reasons.append(f"AUC(LC vs другие раки) {float(auc_other):.3f} ~ 0.5: маркер пан-раковый")
        else:
            modifier = "lung_enriched"

    return {"verdict": verdict, "modifier": modifier, "reasons": reasons}
