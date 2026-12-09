import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("collect_downloads", Path(__file__).parents[1] / "scripts/collect_downloads.py")
metrics = importlib.util.module_from_spec(spec)
spec.loader.exec_module(metrics)


def payload(rows, package="blade-spatial"):
    return {"package": package, "type": "overall_downloads", "data": rows}


def row(day, count, category="without_mirrors"):
    return {"date": day, "downloads": count, "category": category}


def test_overlap_corrections_and_old_history():
    old = {"2020-01-01": 4, "2026-12-01": 2}
    response = payload([row("2026-12-01", 3), row("2026-12-02", 5), row("2026-12-02", 99, "with_mirrors")])
    merged = metrics.merge_counts(old, response, "blade_spatial")
    assert merged == {"2020-01-01": 4, "2026-12-01": 3, "2026-12-02": 5}
    assert metrics.merge_counts(merged, response, "blade_spatial") == merged


@pytest.mark.parametrize("response", [payload([]), payload([row("2026-12-01", -1)]),
                                      payload([row("2026-12-01", True)]),
                                      payload([row("2026-12-01", 1)], "blade")])
def test_reject_bad_or_unavailable_data(response):
    with pytest.raises(ValueError):
        metrics.merge_counts({}, response, "blade_spatial")


def test_missing_days_are_not_zero():
    summary = metrics.report({"2026-12-01": 2, "2026-12-03": 3}, "blade-spatial")
    assert "Incomplete | 2/7 days" in summary
    assert "2 of 3 dates" in summary
    assert "not an all-time total" in summary
