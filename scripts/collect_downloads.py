"""Archive daily PyPI Stats counts; stdlib only, one API call per run."""
import argparse
import csv
from datetime import date, datetime, timedelta, timezone
import json
import os
from pathlib import Path
import re
from urllib.request import Request, urlopen


def normalize(name):
    return re.sub(r"[-_.]+", "-", name).lower()


def merge_counts(existing, payload, package):
    if normalize(payload.get("package", "")) != normalize(package):
        raise ValueError("API returned a different package")
    if payload.get("type") != "overall_downloads":
        raise ValueError("Unexpected API response type")
    merged = dict(existing)
    received = 0
    for row in payload["data"]:
        if row["category"] != "without_mirrors":
            continue
        day = date.fromisoformat(row["date"]).isoformat()
        count = row["downloads"]
        if type(count) is not int or count < 0:
            raise ValueError("Invalid download count")
        merged[day] = count  # replace overlapping dates, never add them twice
        received += 1
    if not received:
        raise ValueError("No non-mirror data available; do not record zeros")
    return dict(sorted(merged.items()))


def report(counts, package):
    last = date.fromisoformat(max(counts))
    lines = ["# PyPI downloads: " + package, "",
             "Source: https://pypistats.org/packages/" + normalize(package), "",
             "Known mirrors excluded. Downloads are not unique users.", "",
             "Latest available date: " + last.isoformat(), "",
             "| Window ending on latest available date | Downloads | Coverage |",
             "| --- | ---: | --- |"]
    for days in (7, 30):
        keys = [(last - timedelta(days=i)).isoformat() for i in range(days)]
        present = [key for key in keys if key in counts]
        value = str(sum(counts[key] for key in present)) if len(present) == days else "Incomplete"
        lines.append("| Last {} days | {} | {}/{} days |".format(days, value, len(present), days))
    first = date.fromisoformat(min(counts))
    expected = (last - first).days + 1
    lines += ["", "Archived period: {} through {} ({} of {} dates).".format(first, last, len(counts), expected),
              "Archived observed total: {:,}. This is not an all-time total.".format(sum(counts.values())), ""]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", default="blade_spatial")
    parser.add_argument("--output-dir", type=Path, default=Path("metrics"))
    args = parser.parse_args()
    package = normalize(args.package)
    if not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", package):
        parser.error("Invalid PyPI name")
    output = args.output_dir / package
    history = output / "daily.csv"
    existing = {}
    if history.exists():
        with history.open(newline="", encoding="utf-8") as stream:
            existing = {row["date"]: int(row["downloads"]) for row in csv.DictReader(stream)}
    request = Request("https://pypistats.org/api/packages/" + package + "/overall?mirrors=false",
                      headers={"User-Agent": "BLADE-download-archive/1.0 (github.com/KummerfeldLab/BLADE)"})
    with urlopen(request, timeout=60) as response:
        payload = json.load(response)
    merged = merge_counts(existing, payload, package)
    output.mkdir(parents=True, exist_ok=True)
    temporary = history.with_suffix(".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["date", "downloads"])
        writer.writerows(merged.items())
    temporary.replace(history)
    fetched = datetime.now(timezone.utc).isoformat()
    (output / "latest-response.json").write_text(json.dumps({"fetched_at": fetched, "response": payload}, indent=2) + "\n", encoding="utf-8")
    summary = report(merged, package)
    (output / "README.md").write_text(summary, encoding="utf-8")
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as stream:
            stream.write(summary)
    print(summary)


if __name__ == "__main__":
    main()
