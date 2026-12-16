"""Генерация отчёта из results/metrics.json (запуск: python -m src.run_report)."""
import json
from pathlib import Path

from src.report import render_report


def main():
    metrics = json.loads(Path("results/metrics.json").read_text(encoding="utf-8"))
    text = render_report(metrics)
    Path("results/report.md").write_text(text, encoding="utf-8")
    print("results/report.md готов")


if __name__ == "__main__":
    main()
