"""Create the synthetic example data in ``data/``.

All genes, interactions, expression values and annotation terms are simulated. They do not
describe any organism. The planted modules are written to ``ground_truth.tsv`` so that
results can be checked against a known answer.
"""

from __future__ import annotations

import random
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent / "data"
SIZES = (18, 15, 12, 11)
EVIDENCE = (
    ("experimental", "simulated binding assay", "physical"),
    ("experimental", "simulated affinity assay", "physical"),
    ("database", "simulated curated database", "pathway"),
    ("predicted", "simulated prediction", "predicted"),
)
HEADER = [
    "source_gene",
    "target_gene",
    "interaction_type",
    "confidence_score",
    "evidence_source",
    "evidence_class",
    "direction",
]


def write(path: Path, header: list[str], rows: list[list[object]]) -> None:
    """Write a tab-separated file with Unix line endings."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(header), *("\t".join(map(str, row)) for row in rows)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def planted_modules() -> list[list[str]]:
    """Return gene names per module; the first gene of each module is its planted hub."""
    names = iter(f"SYN{i:03d}" for i in range(1, sum(SIZES) + 1))
    return [[next(names) for _ in range(size)] for size in SIZES]


def edge_pairs(modules: list[list[str]], rng: random.Random) -> list[tuple[str, str]]:
    """Connect hubs to most of their module, add random inner edges and a few bridges."""
    pairs = set()
    for genes in modules:
        hub, rest = genes[0], genes[1:]
        pairs |= {(hub, gene) for gene in rest if rng.random() < 0.72}
        pairs |= {(a, b) for i, a in enumerate(rest) for b in rest[i + 1 :] if rng.random() < 0.13}
        connected = {gene for pair in pairs for gene in pair}
        pairs |= {(hub, gene) for gene in rest if gene not in connected}
    for i in range(len(modules)):
        first, second = modules[i], modules[(i + 1) % len(modules)]
        pairs.add((min(first[0], second[0]), max(first[0], second[0])))
        for _ in range(2):
            a, b = rng.choice(first[1:]), rng.choice(second[1:])
            pairs.add((min(a, b), max(a, b)))
    return sorted(pairs)


def interaction_rows(pairs: list[tuple[str, str]], rng: random.Random) -> list[list[object]]:
    """Give every pair one or two evidence records."""
    rows: list[list[object]] = []
    for a, b in pairs:
        for evidence, source, kind in rng.sample(EVIDENCE, k=2 if rng.random() < 0.2 else 1):
            low = 0.35 if evidence == "predicted" else 0.6
            rows.append([a, b, kind, f"{rng.uniform(low, 0.99):.3f}", source, evidence, "undirected"])
    return rows


def main() -> None:
    """Write all example files."""
    rng = random.Random(2026)
    generator = np.random.default_rng(2026)
    modules = planted_modules()
    genes = [gene for group in modules for gene in group]
    pairs = edge_pairs(modules, rng)

    rows = interaction_rows(pairs, rng)
    rows.append(
        ["SYN001", "SYN001", "physical", "0.910", "simulated binding assay", "experimental", "undirected"]
    )
    correlated = ["coexpression", "0.880", "simulated correlation", "correlation", "undirected"]
    rows += [["SYN002", "SYN040", *correlated], [pairs[0][0], pairs[0][1], *correlated]]
    # Four deliberate errors show that problems are reported and never dropped silently.
    rows += [
        ["SYN003", "SYN004", "physical", "1.700", "simulated binding assay", "experimental", "undirected"],
        ["SYN005", "", "physical", "0.800", "simulated binding assay", "experimental", "undirected"],
        ["SYN006", "SYN007", "physical", "high", "simulated binding assay", "experimental", "undirected"],
        ["SYN008", "SYN009", "physical"],
    ]
    write(ROOT / "example_interactions/control.tsv", HEADER, rows)

    kept = [pair for pair in pairs if rng.random() < 0.75]
    everyone = [*genes[:-3], "SYN101", "SYN102", "SYN103"]
    allowed = set(everyone)
    new = set()
    while len(new) < 22:
        a, b = sorted(rng.sample(everyone, 2))
        if (a, b) not in pairs:
            new.add((a, b))
    treated = sorted({pair for pair in kept if set(pair) <= allowed} | new)
    write(ROOT / "example_interactions/treated.tsv", HEADER, interaction_rows(treated, rng))

    regulators = ["TFA", "TFB", "TFC", "TFD"]
    directed: list[list[object]] = [
        ["TFA", "TFB", "activation"],
        ["TFB", "TFC", "activation"],
        ["TFC", "TFA", "repression"],
        ["TFC", "TFD", "activation"],
        ["TFD", "TFD", "repression"],
    ]
    for regulator in regulators:
        for target in rng.sample(genes[:24], 8):
            directed.append([regulator, target, rng.choice(["activation", "activation", "repression"])])
    write(
        ROOT / "example_interactions/regulatory.tsv",
        ["regulator", "target_gene", "interaction_type", "evidence_source", "evidence_class", "direction"],
        [[*row, "simulated binding assay", "experimental", "directed"] for row in directed],
    )

    samples = 32
    factors = generator.normal(size=(len(modules), samples))
    lines: list[list[object]] = []
    for k, group in enumerate(modules):
        for i, gene in enumerate(group[:10]):
            sign = -1 if k == 1 and i >= 7 else 1
            signal = sign * 1.1 * factors[k] + generator.normal(scale=0.55, size=samples)
            values = [f"{value:.4f}" for value in 8 + signal]
            if gene in {"SYN003", "SYN020"}:
                for position in generator.choice(samples, size=3, replace=False):
                    values[position] = "NA"
            lines.append([gene, *values])
    lines += [[f"NOISE{i:02d}", *(f"{v:.4f}" for v in generator.normal(8, 1, samples))] for i in range(1, 11)]
    lines.append(["CONST01", *["5.0000"] * samples])
    write(
        ROOT / "example_expression/expression.tsv",
        ["gene", *(f"S{i:02d}" for i in range(1, samples + 1))],
        lines,
    )

    module_of = {gene: k for k, group in enumerate(modules, start=1) for gene in group}
    write(
        ROOT / "example_metadata/genes.tsv",
        ["gene", "description", "chromosome"],
        [[gene, f"simulated gene {i}", f"sim{rng.randint(1, 5)}"] for i, gene in enumerate(genes, start=1)],
    )
    write(
        ROOT / "example_metadata/ground_truth.tsv",
        ["gene", "planted_module"],
        [[g, module_of[g]] for g in genes],
    )

    annotation: list[list[object]] = []
    terms = [(f"SIM:{k:04d}", f"simulated process {k}", modules[k - 1]) for k in (1, 2, 3)]
    for term, name, group in terms:
        members = rng.sample(group, round(0.7 * len(group))) + rng.sample(
            [g for g in genes if g not in group], 3
        )
        annotation += [[term, name, "simulated", gene] for gene in sorted(members)]
    for k in range(4, 13):
        annotation += [
            [f"SIM:{k:04d}", f"simulated background term {k}", "simulated", gene]
            for gene in sorted(rng.sample(genes, rng.randint(6, 15)))
        ]
    write(ROOT / "example_metadata/annotations.tsv", ["term_id", "term_name", "category", "gene"], annotation)


if __name__ == "__main__":
    main()
