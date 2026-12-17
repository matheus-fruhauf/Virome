#!/usr/bin/env python3
"""Create a display-only midpoint-rooted copy of a consensus tree.

Reads an all-compatible MrBayes NEXUS consensus or a supported Newick tree.
Posterior probabilities are attached to unrooted splits before rerooting and
reattached by the same splits afterwards. No taxon count, study identifier or
focal clade is inferred or imposed. The source consensus is left unchanged, and
its other MrBayes annotations are not transferred to the display copy.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import io
import math
import re
from itertools import combinations
from pathlib import Path

from Bio import Phylo


def tip_names(tree):
    names = [tip.name for tip in tree.get_terminals()]
    if any(not name for name in names) or len(set(names)) != len(names):
        raise ValueError("Tree tips must have nonempty, unique identifiers")
    return frozenset(names)


def split_key(descendants, all_tips):
    """Canonical representation of an unrooted edge, independent of root."""
    a = tuple(sorted(descendants))
    b = tuple(sorted(all_tips.difference(descendants)))
    return min((a, b), key=lambda side: (len(side), side))


def nontrivial_splits(tree):
    all_tips = tip_names(tree)
    result = set()
    for clade in tree.find_clades():
        if clade is tree.root:
            continue
        descendants = frozenset(t.name for t in clade.get_terminals())
        if 1 < len(descendants) < len(all_tips) - 1:
            result.add(split_key(descendants, all_tips))
    return result


def support_by_split(tree):
    """Return edge support; reject conflicting labels for the same split."""
    all_tips = tip_names(tree)
    supports = {}
    for clade in tree.find_clades():
        if clade is tree.root or clade.is_terminal():
            continue
        value = clade.confidence
        comment = getattr(clade, "comment", None) or ""
        match = re.search(r"(?:^|[&,\s\[])prob\s*=\s*([0-9.eE+-]+)", comment)
        if match:
            annotated = float(match.group(1))
            if value is not None and not math.isclose(value, annotated, abs_tol=1e-10):
                raise ValueError("Conflicting numeric and annotated posterior support")
            value = annotated
        if value is None:
            continue
        if not math.isfinite(value):
            raise ValueError("Nonfinite support value")
        descendants = frozenset(t.name for t in clade.get_terminals())
        key = split_key(descendants, all_tips)
        if key in supports and not math.isclose(supports[key], value, abs_tol=1e-10):
            raise ValueError(f"Conflicting support values for split {key}")
        supports[key] = value
    return supports


def attach_supports(tree, supports):
    all_tips = tip_names(tree)
    for clade in tree.find_clades():
        clade.confidence = None
        clade.comment = None
        if clade is tree.root or clade.is_terminal():
            continue
        descendants = frozenset(t.name for t in clade.get_terminals())
        clade.confidence = supports.get(split_key(descendants, all_tips))


def read_tree(path, tree_name="con_all_compat"):
    """Read source tree and use Bio.Phylo's NEXUS translation support."""
    path = Path(path)
    source = path.read_text(encoding="utf-8-sig")
    fmt = "nexus" if source.lstrip().upper().startswith("#NEXUS") else "newick"
    trees = list(Phylo.parse(io.StringIO(source), fmt))
    if fmt == "nexus":
        named = [tree for tree in trees if tree.name == tree_name]
        if len(named) == 1:
            tree = named[0]
        else:
            available = ", ".join(str(tree.name) for tree in trees)
            raise ValueError(f"NEXUS tree {tree_name!r} not found uniquely; available: {available}")
    elif len(trees) == 1:
        tree = trees[0]
    else:
        raise ValueError("Expected exactly one Newick tree")
    # Bio.Nexus retains outer quotes on translated labels in some releases.
    for tip in tree.get_terminals():
        if tip.name and len(tip.name) >= 2 and tip.name[0] == tip.name[-1] == "'":
            tip.name = tip.name[1:-1].replace("''", "'")
    tip_names(tree)
    return tree


def pairwise_distances(tree):
    return {(a, b): tree.distance(a, b) for a, b in combinations(sorted(tip_names(tree)), 2)}


def validate_preserved(original, derived, tolerance=1e-9):
    if tip_names(original) != tip_names(derived):
        raise ValueError("Terminal set changed during midpoint rooting")
    if nontrivial_splits(original) != nontrivial_splits(derived):
        raise ValueError("Unrooted topology changed during midpoint rooting")
    old_support, new_support = support_by_split(original), support_by_split(derived)
    if old_support.keys() != new_support.keys():
        raise ValueError("Supported split set changed during midpoint rooting")
    for key, value in old_support.items():
        if not math.isclose(value, new_support[key], rel_tol=tolerance, abs_tol=tolerance):
            raise ValueError(f"Support changed for split {key}")
    old_distances, new_distances = pairwise_distances(original), pairwise_distances(derived)
    largest_error = 0.0
    for pair, old in old_distances.items():
        new = new_distances[pair]
        largest_error = max(largest_error, abs(old - new))
        if not math.isclose(old, new, rel_tol=tolerance, abs_tol=tolerance):
            raise ValueError(f"Patristic distance changed for {pair}: {old} -> {new}")
    if not math.isclose(original.total_branch_length(), derived.total_branch_length(),
                        rel_tol=tolerance, abs_tol=tolerance):
        raise ValueError("Total branch length changed during midpoint rooting")
    return largest_error


def midpoint_copy(source):
    if len(tip_names(source)) < 3:
        raise ValueError("Midpoint display requires at least three tips")
    for clade in source.find_clades():
        length = clade.branch_length
        if clade is source.root and length is None:
            continue
        if length is None or not math.isfinite(length) or length < 0:
            raise ValueError("Midpoint rooting requires finite, nonnegative branch lengths")
    if max(pairwise_distances(source).values()) <= 0:
        raise ValueError("Midpoint rooting requires a positive tip-to-tip distance")
    supports = support_by_split(source)
    derived = copy.deepcopy(source)
    stem = derived.root.branch_length
    derived.root.branch_length = 0.0
    derived.root_at_midpoint()
    derived.root.branch_length = stem
    derived.rooted = True
    attach_supports(derived, supports)
    validate_preserved(source, derived)
    return derived


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("consensus", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("validation", type=Path)
    parser.add_argument("--expected-taxa", type=int)
    parser.add_argument("--tree-name", default="con_all_compat")
    args = parser.parse_args()
    if len({p.resolve() for p in (args.consensus, args.output, args.validation)}) != 3:
        parser.error("Source, output and validation paths must differ")
    try:
        source = read_tree(args.consensus, args.tree_name)
        count = len(tip_names(source))
        if args.expected_taxa is not None and count != args.expected_taxa:
            raise ValueError(f"Expected {args.expected_taxa} tips, found {count}")
        derived = midpoint_copy(source)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        buffer = io.StringIO()
        Phylo.write(derived, buffer, "newick", format_confidence="%.15g", format_branch_length="%.15g")
        serialized = buffer.getvalue()
        reread = Phylo.read(io.StringIO(serialized), "newick")
        largest_error = validate_preserved(source, reread)
        args.output.write_text(serialized, encoding="utf-8", newline="\n")
        args.validation.parent.mkdir(parents=True, exist_ok=True)
        args.validation.write_text("\n".join([
            f"source_consensus\t{args.consensus.name}",
            f"output_midpoint_rooted\t{args.output.name}",
            f"terminal_count\t{count}",
            "terminal_set_preserved\ttrue",
            "unrooted_splits_preserved\ttrue",
            "split_support_preserved\ttrue",
            f"supported_split_count\t{len(support_by_split(source))}",
            f"maximum_pairwise_distance_error\t{largest_error:.15g}",
            f"original_total_branch_length\t{source.total_branch_length():.15g}",
            f"rooted_total_branch_length\t{reread.total_branch_length():.15g}",
            "rooting_purpose\tdisplay only; no topology or support imposed",
            "other_annotations\tretained in source consensus, omitted from display copy",
            f"source_sha256\t{hashlib.sha256(args.consensus.read_bytes()).hexdigest()}",
            f"rooted_sha256\t{hashlib.sha256(args.output.read_bytes()).hexdigest()}",
        ]) + "\n", encoding="utf-8", newline="\n")
    except (OSError, ValueError) as error:
        parser.exit(2, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
