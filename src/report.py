"""Генерация markdown-отчёта по результатам анализа."""

def render_report(results: dict) -> str:
    """results: ключи — данные для отчёта:
        n_case, n_ctrl, auc, auc_ci, adjusted_coef, adjusted_p,
        n_loci_fdr05, top_loci (list[tuple[name, fdr]]),
        auc_case_vs_other, auc_other_vs_ctrl, control_te_auc (dict),
        verdict (dict из verdict.evaluate_verdict), notes (list[str]).
    """
    v = results["verdict"]
    ru = {"green": "ЗЕЛЁНЫЙ", "yellow": "ЖЁЛТЫЙ", "red": "КРАСНЫЙ"}
    lines = [
        "# Отчёт MVP: HERV-K в плазме при раннем выявлении LUAD",
        "",
        f"**Вердикт: {ru.get(v['verdict'], v['verdict'])}**"
        f" (модификатор специфичности: {v['modifier']})",
        "",
        "## Когорта",
        "",
        f"- Больные раком лёгкого: {results['n_case']}",
        f"- Здоровые доноры: {results['n_ctrl']}",
        "",
        "## Первичный эндпоинт",
        "",
        f"- AUC (HERV-K HML-2, семейство, LC vs HD): **{results['auc']:.3f}** "
        f"(95% CI: {results['auc_ci'][0]:.3f}–{results['auc_ci'][1]:.3f})",
    ]
    if results.get("auc_early_vs_ctrl") is not None:
        eci = results.get("auc_early_ci") or [float("nan")] * 2
        lines.append(f"- AUC (I–II против HD): {results['auc_early_vs_ctrl']:.3f} "
                     f"(95% CI: {eci[0]:.3f}–{eci[1]:.3f})")
    lines += [
        f"- Скорректированная регрессия (конфаундеры: {', '.join(results.get('covariates_used', []))}): "
        f"коэффициент HERV-K = {results['adjusted_coef']:.3f}, p = {results['adjusted_p']:.4g}",
        "",
    ]
    mapping = results.get("mapping") or {}
    if mapping:
        lines += [
            "## Маппинг",
            "",
            f"- Медиана доли мультимаппящихся ридов: "
            f"{mapping.get('median_multi_fraction', float('nan')):.3f}",
            f"- Минимум выравненных ридов на образец: "
            f"{mapping.get('min_total_mapped', float('nan')):.0f}",
            "",
        ]
    lines += [
        "## Локусный уровень",
        "",
        f"- Локусов с FDR < 0.05: {results['n_loci_fdr05']}",
    ]
    if results.get("top_loci"):
        lines.append("- Топ локусы (FDR):")
        for name, fdr in results["top_loci"]:
            lines.append(f"  - {name}: {fdr:.3g}")
    lines += [
        "",
        "## Специфичность",
        "",
        f"- AUC (LC vs другие раки): {fmt(results.get('auc_case_vs_other'))}",
        f"- AUC (другие раки vs HD): {fmt(results.get('auc_other_vs_ctrl'))}",
        "",
        "## Негативные контроли (TE-семейства)",
        "",
    ]
    for fam, a in (results.get("control_te_auc") or {}).items():
        lines.append(f"- {fam}: AUC {a:.3f}")
    if results.get("notes"):
        lines += ["", "## Примечания", ""]
        lines += [f"- {n}" for n in results["notes"]]
    lines += ["", "## Обоснование вердикта", ""]
    lines += [f"- {r}" for r in v["reasons"]]
    return "\n".join(lines) + "\n"


def fmt(x):
    return "не считался" if x is None else f"{x:.3f}"
