"""Core design: constrained enumeration and a subset of R1 penalty terms."""

from dataclasses import asdict
from heapq import nsmallest

from dna_utils import (
    complementarity_metrics,
    gc_percent,
    parse_dna_text,
    reverse_complement,
    wallace_tm,
)
from models import DesignConfig, Primer


def penalty_breakdown(length, tm, config):
    """R1-inspired length/Tm deviations, not a PCR success probability."""
    length_penalty = (
        config.length_weight * abs(length - config.optimal_length)
    )
    tm_penalty = config.tm_weight * abs(tm - config.optimal_tm)
    return {
        "length_penalty": length_penalty,
        "tm_penalty": tm_penalty,
        "total": length_penalty + tm_penalty,
    }


def _generate_candidates(sequence, low, high, strand, config):
    """Enumerate primers wholly within [low, high), using first-failure counts."""
    accepted = []
    counts = {
        "examined": 0,
        "gc_rejected": 0,
        "tm_rejected": 0,
        "accepted": 0,
    }
    for start in range(low, high):
        for length in range(config.min_length, config.max_length + 1):
            end = start + length
            if end > high:
                continue
            counts["examined"] += 1
            template_segment = sequence[start:end]
            if strand == "+":
                oligo = template_segment
            else:
                oligo = reverse_complement(template_segment)
            gc = gc_percent(oligo)
            if not config.min_gc <= gc <= config.max_gc:
                counts["gc_rejected"] += 1
                continue
            tm = wallace_tm(oligo)
            if not config.min_tm <= tm <= config.max_tm:
                counts["tm_rejected"] += 1
                continue
            score = penalty_breakdown(length, tm, config)["total"]
            accepted.append(
                Primer(oligo, start, end, strand, gc, tm, score)
            )
            counts["accepted"] += 1
    return accepted, counts


def _primer_to_dict(primer, config):
    """Serialize coordinates, properties, penalties and self-complementarity."""
    return {
        "sequence_5to3": primer.sequence,
        "strand": primer.strand,
        "start_1based": primer.start + 1,
        "end_1based_inclusive": primer.end,
        "length_nt": len(primer.sequence),
        "gc_percent": primer.gc,
        "tm_c_estimate": primer.tm,
        "penalty": penalty_breakdown(len(primer.sequence), primer.tm, config),
        "self_complementarity": complementarity_metrics(
            primer.sequence, primer.sequence
        ),
    }


def design_primers(text, target_start, target_end, config=None):
    """Public interface: one-based inclusive target in, JSON-compatible dict out."""
    if config is None:
        config = DesignConfig()
    if not isinstance(config, DesignConfig):
        raise TypeError("config must be a DesignConfig instance.")
    name, sequence = parse_dna_text(text)
    if len(sequence) > 10000:
        raise ValueError("This teaching version supports at most 10,000 bp.")
    for value in (target_start, target_end):
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError("Target coordinates must be integers.")
    if not 1 <= target_start <= target_end <= len(sequence):
        raise ValueError("Require 1 <= target_start <= target_end <= sequence length.")
    target_low = target_start - 1
    target_high = target_end
    left_low = max(0, target_low - config.search_window)
    right_high = min(len(sequence), target_high + config.search_window)
    forward, forward_counts = _generate_candidates(
        sequence, left_low, target_low, "+", config
    )
    reverse, reverse_counts = _generate_candidates(
        sequence, target_high, right_high, "-", config
    )
    pair_counts = {
        "examined": 0,
        "product_rejected": 0,
        "tm_difference_rejected": 0,
        "accepted": 0,
    }

    def feasible_pairs():
        """Yield eligible pairs, examining every accepted candidate combination."""
        for left in forward:
            for right in reverse:
                pair_counts["examined"] += 1
                product_length = right.end - left.start
                if not config.min_product <= product_length <= config.max_product:
                    pair_counts["product_rejected"] += 1
                    continue
                tm_difference = abs(left.tm - right.tm)
                if tm_difference > config.max_tm_difference:
                    pair_counts["tm_difference_rejected"] += 1
                    continue
                pair_counts["accepted"] += 1
                yield left, right, product_length, tm_difference

    def ranking_key(pair):
        """Order by total penalty, then coordinates for deterministic ties."""
        left, right, _, _ = pair
        return (
            left.penalty + right.penalty,
            left.start, left.end, right.start, right.end,
        )

    selected = nsmallest(config.top_n, feasible_pairs(), key=ranking_key)
    results = []
    for rank, (left, right, product_length, tm_diff) in enumerate(
        selected, start=1
    ):
        results.append({
            "rank": rank,
            "total_penalty": left.penalty + right.penalty,
            "forward": _primer_to_dict(left, config),
            "reverse": _primer_to_dict(right, config),
            "tm_difference_c": tm_diff,
            "product_start_1based": left.start + 1,
            "product_end_1based_inclusive": right.end,
            "product_length_bp": product_length,
            "cross_complementarity": complementarity_metrics(
                left.sequence, right.sequence
            ),
        })
    messages = []
    if target_low - left_low < config.min_length:
        messages.append("Left flank is too short for a forward primer.")
    if right_high - target_high < config.min_length:
        messages.append("Right flank is too short for a reverse primer.")
    if not forward:
        messages.append("No forward candidates passed GC/Tm filters.")
    if not reverse:
        messages.append("No reverse candidates passed GC/Tm filters.")
    if forward and reverse and not results:
        messages.append(
            "Candidates exist, but no pairs passed product-length "
            "and pair-Tm-difference filters."
        )
    if results:
        messages.append(
            "Candidates are ranked by teaching penalty, "
            "not predicted experimental success."
        )
    return {
        "sequence": {
            "name": name,
            "dna": sequence,
            "length_bp": len(sequence),
            "gc_percent": gc_percent(sequence),
        },
        "target": {
            "start_1based": target_start,
            "end_1based_inclusive": target_end,
        },
        "settings": asdict(config),
        "counts": {
            "forward": forward_counts,
            "reverse": reverse_counts,
            "pairs": pair_counts,
            "returned": len(results),
        },
        "warnings": [
            "Educational use only; not validated for experimental design.",
            "Tm uses the approximate Wallace rule.",
            "No genome-wide specificity checking is performed.",
            "Complementarity counts are not thermodynamic predictions.",
        ],
        "messages": messages,
        "pairs": results,
    }
