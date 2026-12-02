"""Paired AC comparisons on identical archived AA graphs, with local cohort reports."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

from .inputs import safe_id
from .statistics import interval_jaccard, subtract_intervals


def _tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                key: json.dumps(value, ensure_ascii=False, sort_keys=True)
                if isinstance(value, (list, dict, tuple)) else value
                for key, value in row.items()
            })


META = ("sample_id", "patient_id", "cancer_type", "aa_id", "reference_build")
RUN = (*META, "ac_id", "role", "aa_identity", "aa_scope", "sample_complete", "status", "reason", "supported_labels",
       "ac_executed", "cache_hit", "run_path", "ac_output_path")
CALL = (*RUN, "amplicon_id", "amplicon_status", "decomposition_class", "labels", "category_status",
        "intervals", "label_intervals")
COMPARE = (*META, "comparison", "old_ac", "reference_ac", "old_status", "reference_status", "aa_identity", "aa_scope", "sample_complete")
PAIR = (*COMPARE, "status", "reason", "n_amplicons", "common_labels", "old_only_supported",
        "reference_only_supported", "n_label_matches", "common_label_agreement", "signal_amplicon_agreement",
        "n_signal_amplicons", "n_interval_amplicons", "n_changed_interval_amplicons", "interval_jaccard",
        "candidate_only_feature_bp", "reference_only_feature_bp", "old_ecDNA", "reference_ecDNA")
CHANGE = (*COMPARE, "amplicon_id", "common_labels_removed", "common_labels_added", "old_labels",
          "reference_labels", "common_label_match", "interval_jaccard", "intervals_removed", "intervals_added",
          "label_interval_changes")
SUMMARY = ("comparison", "old_ac", "reference_ac", "stratum", "cancer_type", "n_submitted", "status_counts",
           "n_evaluable", "n_complete_classified", "n_ecDNA_pairs", "n_documented_whole_zero", "n_zero_scope_limited",
           "n_ecDNA_including_confirmed_zero", "old_positive_pct_including_zero", "reference_positive_pct_including_zero",
           "old_ecDNA_positive", "reference_ecDNA_positive",
           "negative_to_positive", "positive_to_negative", "sample_delta_pp", "n_ecDNA_patients",
           "patient_delta_pp", "n_signal_samples", "n_signal_patients", "signal_agreement", "signal_mean_unit",
           "n_label_amplicons", "n_label_matches", "n_label_patients", "common_label_agreement", "label_mean_unit",
           "n_interval_samples", "n_interval_patients", "n_interval_amplicons", "n_changed_interval_amplicons",
           "candidate_only_feature_bp", "reference_only_feature_bp", "interval_jaccard", "interval_mean_unit")


def _normal_run(record):
    row = dict(record)
    for key in META:
        row.setdefault(key, "")
    row["aa_scope"] = row.get("archive_scope") or row.get("aa_scope", "")
    row["sample_complete"] = row.get("sample_complete", True) and row["aa_scope"] not in {
        "provided_pairs", "selected_regions", "unknown_scope", "unknown",
    }
    row.setdefault("role", "executed")
    row.setdefault("supported_labels", [])
    row.setdefault("amplicons", [])
    return row


def _amps(record):
    amps = {str(a["amplicon_id"]): a for a in record["amplicons"]}
    if len(amps) != len(record["amplicons"]):
        raise ValueError("Duplicate amplicon ID within an AC result")
    return amps


def _run_paths(row, out):
    if not row.get("run_dir"):
        return
    path = Path(row["run_dir"]).resolve()
    try:
        relative = path.relative_to(out.resolve())
    except ValueError:
        return
    row["run_path"] = relative.as_posix()
    if (row["role"] == "historical" or row.get("ac_executed") or relative.parts[:1] == ("jobs",)) and (path / "ac").is_dir():
        row["ac_output_path"] = (relative / "ac").as_posix()


def _call_rows(records, *, include_empty=False):
    for record in records:
        for amp in record["amplicons"] or ([{}] if include_empty else []):
            status = amp.get("status", "ok") if amp else record["status"]
            evaluable = record["status"] == "ok" and status in {"ok", "not_detected"}
            labels = set(amp.get("labels", ()))
            categories = {}
            for label in sorted({"ecDNA", "BFB", "FAN"} | set(record["supported_labels"])):
                if label not in record["supported_labels"]:
                    state = "unsupported" if record["supported_labels"] else "unknown_support"
                elif not evaluable:
                    state = "unevaluable"
                else:
                    state = "detected" if label in labels else "not_detected"
                categories[label] = state
            yield {**record, **amp, "status": record["status"], "amplicon_status": status, "category_status": categories}


def _historical_changes(old, ref):
    fields = dict(sample_id=old["sample_id"], comparison="archived_labels_descriptive", archived_ac=old["ac_id"],
                  reference_ac=ref["ac_id"], old_status=old["status"], reference_status=ref["status"],
                  proven_same_graph_and_runtime=old.get("historical_verified") is True)
    if not old["reference_build"] or old["reference_build"] != ref["reference_build"]:
        yield dict(fields, status="build_mismatch")
        return
    a, b = _amps(old), _amps(ref)
    if not a or not b:
        yield dict(fields, status="no_matched_inventory")
        return
    for name in sorted(a.keys() | b.keys()):
        first, second = a.get(name), b.get(name)
        result = dict(fields, amplicon_id=name, old_labels=None, reference_labels=None)
        for amp, dest in ((first, "old_labels"), (second, "reference_labels")):
            if amp and amp.get("status", "ok") in {"ok", "not_detected"}:
                result[dest] = sorted(amp["labels"])
        if old["status"] == ref["status"] == "ok" and result["old_labels"] is not None and result["reference_labels"] is not None:
            result["status"] = "matched_id"
            result["labels_removed"] = sorted(set(result["old_labels"]) - set(result["reference_labels"]))
            result["labels_added"] = sorted(set(result["reference_labels"]) - set(result["old_labels"]))
        else:
            result["status"] = "unmatched_or_unevaluable"
        yield result


def _pair(old, ref):
    historical = old.get("role") == "historical"
    fields = {key: old[key] for key in META}
    fields.update(comparison="historical_to_reference" if historical else "controlled_AC",
                  old_ac=old["ac_id"], reference_ac=ref["ac_id"], old_status=old["status"],
                  reference_status=ref["status"], aa_identity=old.get("aa_identity"), aa_scope=old["aa_scope"],
                  sample_complete=old["sample_complete"] and ref["sample_complete"])
    row = dict(fields)

    def excluded(status, reason):
        return dict(row, status=status, reason=reason), []

    if historical and old.get("historical_verified") is not True:
        return excluded("historical_unverified", "Historical version or graph provenance unverified")
    zero = old["status"] == ref["status"] == "zero_amplicons"
    if not zero and (old["status"] != "ok" or ref["status"] != "ok"):
        return excluded("unevaluable", f"AC statuses {old['status']} / {ref['status']}")
    if not old.get("aa_identity") or old["aa_identity"] != ref.get("aa_identity"):
        return excluded("identity_mismatch", "Unverified or different archived AA inputs")
    if not old["reference_build"] or old["reference_build"] != ref["reference_build"]:
        return excluded("build_mismatch", "Reference genome missing or different")
    if zero:
        row["common_labels"] = sorted(set(old["supported_labels"]) & set(ref["supported_labels"]))
        if row["sample_complete"]:
            return excluded("zero_amplicons", "Confirmed whole-sample zero upstream reconstructions")
        return excluded("zero_scope_limited", "Zero reconstructions within limited or unknown scope")
    a, b = _amps(old), _amps(ref)
    if not a or a.keys() != b.keys():
        return excluded("incomplete", "Different or empty amplicon inventories on the same AA input")
    if any(x.get("status", "ok") not in {"ok", "not_detected"} for x in (*a.values(), *b.values())):
        return excluded("incomplete", "A component amplicon was unevaluable")
    support_a, support_b = set(old["supported_labels"]), set(ref["supported_labels"])
    common = support_a & support_b
    row.update(n_amplicons=len(a), common_labels=sorted(common), old_only_supported=sorted(support_a - support_b),
               reference_only_supported=sorted(support_b - support_a))
    if not common:
        return excluded("unsupported", "No shared supported classification category")
    details, signal = [], []
    any_old, any_ref = set(), set()
    for ident in sorted(a):
        x, y = a[ident], b[ident]
        first, second = set(x["labels"]), set(y["labels"])
        any_old.update(first)
        any_ref.update(second)
        match = (first & common) == (second & common)
        if (first | second) & common:
            signal.append(match)
        before, after = x.get("intervals"), y.get("intervals")
        detail = dict(fields, amplicon_id=ident, common_labels_removed=sorted((first - second) & common),
                      common_labels_added=sorted((second - first) & common), old_labels=sorted(first),
                      reference_labels=sorted(second), common_label_match=match)
        if before is not None and after is not None:
            detail.update(interval_jaccard=interval_jaccard(before, after),
                          intervals_removed=subtract_intervals(before, after),
                          intervals_added=subtract_intervals(after, before))
        maps = x.get("label_intervals"), y.get("label_intervals")
        if all(isinstance(m, dict) for m in maps):
            footprint = {}
            for label in sorted((first | second) & common):
                if (label in first and label not in maps[0]) or (label in second and label not in maps[1]):
                    continue
                old_regions, new_regions = maps[0].get(label, []), maps[1].get(label, [])
                footprint[label] = dict(jaccard=interval_jaccard(old_regions, new_regions),
                                        removed=subtract_intervals(old_regions, new_regions),
                                        added=subtract_intervals(new_regions, old_regions))
            detail["label_interval_changes"] = footprint
        details.append(detail)
    regions = [d for d in details if d.get("interval_jaccard") is not None]
    row.update(n_interval_amplicons=len(regions),
               n_changed_interval_amplicons=sum(bool(d["intervals_removed"] or d["intervals_added"]) for d in regions),
               interval_jaccard=mean(d["interval_jaccard"] for d in regions) if regions else None,
               candidate_only_feature_bp=sum(e - s for d in regions for _, s, e in d["intervals_removed"]),
               reference_only_feature_bp=sum(e - s for d in regions for _, s, e in d["intervals_added"]))
    n_matches = sum(d["common_label_match"] for d in details)
    row.update(n_label_matches=n_matches, common_label_agreement=n_matches / len(details),
               n_signal_amplicons=len(signal), signal_amplicon_agreement=mean(signal) if signal else None)
    if not (old["sample_complete"] and ref["sample_complete"]):
        scope = "provided_pairs_only" if row["aa_scope"] == "provided_pairs" else "scope_limited"
        return dict(row, status=scope, reason="Paired amplicons evaluable; whole-sample scope unconfirmed"), details
    if "ecDNA" in common:
        row.update(old_ecDNA=int("ecDNA" in any_old), reference_ecDNA=int("ecDNA" in any_ref))
    return dict(row, status="ok", reason=""), details


def _patient_means(rows, value):
    grouped = defaultdict(list)
    for r in rows:
        if not r["patient_id"]:
            return []  # The number of independent patients is unknown.
        grouped[r["patient_id"]].append(value(r))
    return [mean(v) for v in grouped.values()]


def _descriptive_mean(rows, key):
    if not rows:
        return None, None, 0
    patients = _patient_means(rows, lambda r: r[key])
    if patients:
        return mean(patients), "patient", len(patients)
    return mean(r[key] for r in rows), "sample", 0


def _summary(rows, old_ac, reference, stratum, cancer):
    valid = [r for r in rows if r["status"] in {"ok", "provided_pairs_only", "scope_limited"}]
    zeros = [r for r in rows if r["status"] == "zero_amplicons"]
    ec = [r for r in valid if r.get("old_ecDNA") is not None]
    sig = [r for r in valid if r.get("signal_amplicon_agreement") is not None]
    n_including_zero = len(ec) + sum("ecDNA" in r["common_labels"] for r in zeros)
    delta = _patient_means(ec, lambda r: r["reference_ecDNA"] - r["old_ecDNA"])
    avg, label_unit, n_label = _descriptive_mean(valid, "common_label_agreement")
    signal_avg, signal_unit, n_signal = _descriptive_mean(sig, "signal_amplicon_agreement")
    regions = [r for r in valid if r.get("interval_jaccard") is not None]
    region_avg, region_unit, n_region = _descriptive_mean(regions, "interval_jaccard")
    gain = sum(r["old_ecDNA"] < r["reference_ecDNA"] for r in ec)
    loss = sum(r["old_ecDNA"] > r["reference_ecDNA"] for r in ec)
    return dict(comparison="controlled_AC", old_ac=old_ac, reference_ac=reference, stratum=stratum,
                cancer_type=cancer, n_submitted=len(rows), status_counts=dict(Counter(r["status"] for r in rows)),
                n_evaluable=len(valid), n_complete_classified=sum(r["status"] == "ok" for r in valid),
                n_ecDNA_pairs=len(ec), n_documented_whole_zero=len(zeros),
                n_zero_scope_limited=sum(r["status"] == "zero_scope_limited" for r in rows),
                n_ecDNA_including_confirmed_zero=n_including_zero,
                old_positive_pct_including_zero=100 * sum(r["old_ecDNA"] for r in ec) / n_including_zero if n_including_zero else None,
                reference_positive_pct_including_zero=100 * sum(r["reference_ecDNA"] for r in ec) / n_including_zero if n_including_zero else None,
                old_ecDNA_positive=sum(r["old_ecDNA"] for r in ec),
                reference_ecDNA_positive=sum(r["reference_ecDNA"] for r in ec),
                negative_to_positive=gain, positive_to_negative=loss,
                sample_delta_pp=100 * (gain - loss) / len(ec) if ec else None, n_ecDNA_patients=len(delta),
                patient_delta_pp=100 * mean(delta) if delta else None,
                n_signal_samples=len(sig), n_signal_patients=n_signal, signal_agreement=signal_avg,
                signal_mean_unit=signal_unit, n_label_patients=n_label, common_label_agreement=avg,
                n_label_amplicons=sum(r["n_amplicons"] for r in valid),
                n_label_matches=sum(r["n_label_matches"] for r in valid), label_mean_unit=label_unit,
                n_interval_samples=len(regions), n_interval_patients=n_region,
                n_interval_amplicons=sum(r["n_interval_amplicons"] for r in regions),
                n_changed_interval_amplicons=sum(r["n_changed_interval_amplicons"] for r in regions),
                candidate_only_feature_bp=sum(r["candidate_only_feature_bp"] for r in regions),
                reference_only_feature_bp=sum(r["reference_only_feature_bp"] for r in regions),
                interval_jaccard=region_avg, interval_mean_unit=region_unit)


def _figures(out, groups, reference, totals, changes):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    changed_bp = {}
    for row in changes:
        if row["comparison"] == "controlled_AC":
            intervals = row.get("intervals_added", []) + row.get("intervals_removed", [])
            if intervals:
                changed_bp[row["sample_id"], row["old_ac"], row["amplicon_id"]] = sum(e - s for _, s, e in intervals)
    fig_dir = out / "sample_figures"
    fig_dir.mkdir(exist_ok=True)
    paths = []
    folded = Counter(name.casefold() for name in groups)
    for sample, group in groups.items():
        sample_name = safe_id(sample)
        if folded[sample.casefold()] > 1:
            sample_name += "~" + hashlib.sha256(sample.encode()).hexdigest()[:12]
        versions = sorted(group, key=lambda v: (v != reference, v))
        amps = {v: _amps(group[v]) for v in versions}
        names = sorted(set().union(*(a.keys() for a in amps.values())))
        # Pages keep amplicon labels legible in larger sample archives.
        for page in range(0, max(len(names), 1), 15):
            ids = names[page:page + 15] or [""]
            for start in range(0, len(versions), 5):
                cols = versions[start:start + 5]
                fig = Figure(figsize=(max(6, 2.5 * len(cols) + 1), max(2.4, len(ids) * .65 + 1.7)), layout="constrained")
                FigureCanvasAgg(fig)
                ax = fig.subplots()
                limited = any(not r["sample_complete"] for r in group.values() if r["status"] == "ok")
                scope_title = "   |   supplied amplicons only" if limited else ""
                ax.set_title(f"{sample}   |   AC reference {reference}{scope_title}", loc="left")
                ax.set_xticks(range(len(cols)), [f"AC {v}" for v in cols])
                ax.xaxis.tick_top()
                ax.set_yticks(range(len(ids)), ids)
                ax.set_xlim(-.5, len(cols) - .5)
                ax.set_ylim(len(ids) - .5, -.5)
                for j, version in enumerate(cols):
                    for i, amp_id in enumerate(ids):
                        record = group[version]
                        entry = amps[version].get(amp_id)
                        if record["status"] != "ok" or entry is None:
                            label = record["status"] if record["status"] != "ok" else "missing"
                        elif entry.get("status", "ok") not in {"ok", "not_detected"}:
                            label = entry["status"]
                        else:
                            label = "\n".join(sorted(entry["labels"])) or "None detected"
                            changed = changed_bp.get((sample, version, amp_id))
                            if changed:
                                label += f"\n{changed:,} bp differ"
                        ax.text(j, i, label, ha="center", va="center", fontsize=8)
                page_id = page // 15 * math.ceil(len(versions) / 5) + start // 5 + 1
                suffix = f"~p{page_id}" if len(names) > 15 or len(versions) > 5 else ""
                path = fig_dir / f"{sample_name}__ref_AC_{reference}{suffix}.png"
                fig.savefig(path, dpi=120)
                paths.append(dict(figure="sample_classification", sample_id=sample, reference_ac=reference, page=page_id,
                                  path=str(path.relative_to(out))))
    fig = Figure(figsize=(10.5, max(3.3, .72 * len(totals) + 1.9)), layout="constrained")
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    ax.set_title(f"Classification on identical AA inputs   |   reference AC {reference}", loc="left")
    ax.set_xlabel("Mean concordance (%)")
    ax.set_xlim(-2, 103)
    labels = []
    for i, row in enumerate(totals):
        labels.append(f"AC {row['old_ac']}   ({row['n_evaluable']}/{row['n_submitted']} samples)\n"
                      f"{row['n_changed_interval_amplicons']}/{row['n_interval_amplicons']} amplicon footprints changed")
        if row["common_label_agreement"] is None:
            ax.text(2, i, "No evaluable pair", ha="left", va="center", fontsize=8, color="#555")
        for offset, key, color, marker in ((-.21, "common_label_agreement", "#215578", "o"),
                                           (0, "signal_agreement", "#a04c2a", "s"),
                                           (.21, "interval_jaccard", "#207458", "D")):
            value = row[key]
            if value is not None:
                ax.plot(100 * value, i + offset, marker=marker, color=color, markersize=5)
    ax.set_yticks(range(len(totals)), labels)
    ax.invert_yaxis()
    if not totals:
        ax.text(.5, .5, "No other AC versions to compare", transform=ax.transAxes, ha="center")
    ax.plot([], [], "o", color="#215578", label="Label agreement (all)")
    ax.plot([], [], "s", color="#a04c2a", label="Label agreement (signal)")
    ax.plot([], [], "D", color="#207458", label="Feature interval Jaccard")
    fig.legend(loc="outside lower center", ncol=3, frameon=False)
    ladder = f"cohort_ladder_ref_AC_{reference}.png"
    fig.savefig(out / ladder, dpi=145)
    return [dict(figure="cohort_ladder", reference_ac=reference, path=ladder), *paths]


def _markdown(reference, totals, runs):
    samples = {r["sample_id"] for r in runs}
    controlled = [r for r in runs if r["role"] == "executed"]
    n_versions = len({r["ac_id"] for r in controlled})
    n_labeled = sum(r["n_label_amplicons"] for r in totals)
    n_match = sum(r["n_label_matches"] for r in totals)
    n_regions = sum(r["n_interval_amplicons"] for r in totals)
    n_changed = sum(r["n_changed_interval_amplicons"] for r in totals)
    subject = f"样本 **{next(iter(samples))}**" if len(samples) == 1 else f"共 {len(samples)} 份样本"
    summary = f"{subject}，纳入 {n_versions} 个 AC 版本，固定参考为 **AC {reference}**。"
    classified = sum(r["status"] == "ok" for r in controlled)
    summary += f"有分类结果的样本与版本组合为 {classified}/{len(controlled)}。"
    lines = ["# AC 分类结果对照", "", summary, ""]
    reference_amps = [amp for r in controlled if r["ac_id"] == reference and r["status"] == "ok"
                      for amp in r.get("amplicons", []) if amp.get("status", "ok") in {"ok", "not_detected"}]
    if reference_amps:
        distribution = Counter(" + ".join(sorted(amp["labels"])) or "未检出分类标签" for amp in reference_amps)
        counts = "，".join(f"{label} {count} 个" for label, count in distribution.most_common())
        lines.extend([f"参考版共评价 {len(reference_amps)} 个扩增子。分类为 {counts}。", ""])
    if totals:
        lines.extend([f"在每个样本相同的 AA 重建上，{n_labeled} 次扩增子配对比较中有 {n_match} 次分类标签相同。"
                      f"{n_regions} 次可比较的区段中有 {n_changed} 次发生变化。", "",
                      "| AC 版本 | 标签相同 / 可比扩增子 | 区段有变化 / 可比扩增子 | 仅该版覆盖（bp） | 仅参考版覆盖（bp） | 区段 Jaccard |",
                      "|---|---:|---:|---:|---:|---:|"])
    for r in totals:
        total_regions = r["n_interval_amplicons"]
        old_bp = f"{r['candidate_only_feature_bp']:,}" if total_regions else "—"
        ref_bp = f"{r['reference_only_feature_bp']:,}" if total_regions else "—"
        overlap = f"{100 * r['interval_jaccard']:.6f}%" if total_regions else "—"
        lines.append(f"| {r['old_ac']} | {r['n_label_matches']}/{r['n_label_amplicons']} | "
                     f"{r['n_changed_interval_amplicons']}/{total_regions} | {old_bp} | {ref_bp} | {overlap} |")
    lines.extend(["", "标签比较采用两版共同支持的类别。同一扩增子与多个版本配对时按比较次数计数。"
                  "区段 Jaccard 为两版分类区段的交集长度除以并集长度，双方都为空时跳过。"
                  "先在样本内平均，再按患者等权汇总。缺少患者编号时按样本等权。", ""])
    if any(r["n_ecDNA_pairs"] for r in totals):
        lines.extend(["## 整例 ecDNA 状态变化", "",
                      "| AC 版本 | 完整且可比的样本 | 阴转阳 | 阳转阴 |",
                      "|---|---:|---:|---:|"])
        for r in totals:
            denom = r["n_ecDNA_pairs"]
            gain = r["negative_to_positive"] if denom else "—"
            loss = r["positive_to_negative"] if denom else "—"
            lines.append(f"| {r['old_ac']} | {denom} | {gain} | {loss} |")
        lines += ["", "变化方向为从表中版本到固定参考版。经确认的整例零重建数在队列表中单列。"]
    elif controlled and all(r.get("reconstruction_scope", r["aa_scope"]) == "selected_regions" for r in controlled):
        lines.append("本次仅比较选定区域的重建，整例 ecDNA 阳性率无法评价。")
    else:
        lines.append("本次没有可配对评价整例 ecDNA 状态的样本。局部档案、缺失和已确认零重建的数量见队列表。")
    lines += ["", f"[版本天梯图](cohort_ladder_ref_AC_{reference}.png) · [各样本图](figure_index.tsv) · "
              "[统一分类表](unified_amplicon_calls.tsv) · [逐扩增子差异](amplicon_changes.tsv) · "
              "[队列与癌种汇总](cohort_concordance.tsv) · [运行及缺失记录](classification_runs.tsv) · "
              "[历史标签对照](historical_label_changes.tsv)"]
    return "\n".join(lines) + "\n"


def write_cohort_report(out: Path, records: list[dict], reference_ac: str):
    """Write local reports from one fixed AA archive per sample and one row per actual AC run."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    safe_id(reference_ac)
    runs = [_normal_run(r) for r in records]
    for record in runs:
        _run_paths(record, out)
    groups = defaultdict(dict)
    histories = []
    meta = {}
    for row in runs:
        sid = row["sample_id"]
        metadata = tuple(row[k] for k in ("patient_id", "cancer_type", "aa_id", "reference_build"))
        if sid in meta and meta[sid] != metadata:
            raise ValueError(f"Inconsistent sample metadata or multiple AA archives for {sid}")
        meta[sid] = metadata
        if row["role"] == "historical":
            histories.append(row)
        elif row["role"] == "executed":
            if row["ac_id"] in groups[sid]:
                raise ValueError(f"Duplicate AC result for sample {sid} and AC {row['ac_id']}")
            groups[sid][row["ac_id"]] = row
        else:
            raise ValueError(f"Unknown classification role {row['role']}")
    versions = {version for group in groups.values() for version in group} | {reference_ac}
    for sample in meta:
        group = groups[sample]
        for version in sorted(versions - group.keys()):
            patient, cancer, aa_id, build = meta[sample]
            group[version] = _normal_run(dict(sample_id=sample, patient_id=patient, cancer_type=cancer, aa_id=aa_id,
                                              reference_build=build, ac_id=version, status="missing",
                                              reason="No AC result for this version"))
            runs.append(group[version])

    _tsv(out / "classification_runs.tsv", RUN, runs)
    _tsv(out / "amplicon_calls.tsv", CALL, _call_rows(runs))
    reference_runs = [group[reference_ac] for group in groups.values()]
    _tsv(out / "unified_amplicon_calls.tsv", CALL, _call_rows(reference_runs, include_empty=True))
    archived_columns = ("comparison", "sample_id", "archived_ac", "reference_ac", "proven_same_graph_and_runtime",
                        "status", "old_status", "reference_status", "amplicon_id", "old_labels", "reference_labels",
                        "labels_removed", "labels_added")
    archived = (r for old in histories for r in _historical_changes(old, groups[old["sample_id"]][reference_ac]))
    _tsv(out / "historical_label_changes.tsv", archived_columns, archived)
    pairs, details = [], []
    for group in groups.values():
        for version in sorted(group.keys() - {reference_ac}):
            row, amps = _pair(group[version], group[reference_ac])
            pairs.append(row)
            details.extend(amps)
    for old in histories:
        row, amps = _pair(old, groups[old["sample_id"]][reference_ac])
        pairs.append(row)
        details.extend(amps)
    _tsv(out / "sample_pairs.tsv", PAIR, pairs)
    _tsv(out / "amplicon_changes.tsv", CHANGE, details)
    stats, totals = [], []
    for old in sorted(versions - {reference_ac}):
        candidates = [p for p in pairs if p["comparison"] == "controlled_AC" and p["old_ac"] == old]
        total = _summary(candidates, old, reference_ac, "all", "")
        totals.append(total)
        stats.append(total)
        by_cancer = defaultdict(list)
        for p in candidates:
            by_cancer[p["cancer_type"] or "(unknown)"].append(p)
        for cancer, subset in sorted(by_cancer.items()):
            stats.append(_summary(subset, old, reference_ac, "cancer", cancer))
    _tsv(out / "cohort_concordance.tsv", SUMMARY, stats)
    names = _figures(out, groups, reference_ac, totals, details)
    _tsv(out / "figure_index.tsv", ("figure", "sample_id", "reference_ac", "page", "path"), names)
    (out / "cohort_report.md").write_text(_markdown(reference_ac, totals, runs), encoding="utf-8")
