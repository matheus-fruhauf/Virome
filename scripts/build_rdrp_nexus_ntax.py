#!/usr/bin/env python3
"""Build the MrBayes NEXUS configuration used for PZ822702 RdRP."""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks).upper()))
            if not line[1:].split():
                raise ValueError("Empty FASTA identifier")
            name = line[1:].split()[0]
            chunks = []
        else:
            if name is None:
                raise ValueError("Sequence text precedes the first FASTA header")
            chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignment", type=Path)
    parser.add_argument("nexus", type=Path)
    parser.add_argument("validation", type=Path)
    parser.add_argument("--expected-taxa", type=int)
    args = parser.parse_args()
    input_fasta, output_nexus, output_validation = args.alignment, args.nexus, args.validation
    if len({p.resolve() for p in (input_fasta, output_nexus, output_validation)}) != 3:
        parser.error("Alignment, NEXUS and validation paths must differ")
    try:
        records = read_fasta(input_fasta)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    ntax = len(records)
    if ntax < 4:
        parser.error("At least four aligned protein sequences are required")
    if args.expected_taxa is not None and ntax != args.expected_taxa:
        parser.error(f"Expected {args.expected_taxa} taxa, found {ntax}")
    lengths = {len(sequence) for _, sequence in records}
    if len(lengths) != 1:
        raise SystemExit(f"Ragged alignment: {sorted(lengths)}")
    nchar = lengths.pop()
    if nchar == 0:
        parser.error("Empty alignment")
    invalid = sorted(set("".join(sequence for _, sequence in records)) - set("ACDEFGHIKLMNPQRSTVWYBXZ-?"))
    if invalid:
        parser.error(f"Unsupported protein-alignment symbols: {invalid}")
    prefix = output_nexus.stem
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", prefix):
        parser.error("NEXUS output stem must contain only letters, numbers, underscore, dot or hyphen")
    if len({name for name, _ in records}) != len(records):
        raise SystemExit("Duplicate sequence identifiers")

    quoted_names = [("'" + name.replace("'", "''") + "'", sequence) for name, sequence in records]
    max_name = max(len(name) for name, _ in quoted_names)
    matrix = "\n".join(
        f"  {name.ljust(max_name)}  {sequence}"
        for name, sequence in quoted_names
    )
    nexus = f"""#NEXUS

begin data;
  dimensions ntax={ntax} nchar={nchar};
  format datatype=protein gap=- missing=? interleave=no;
  matrix
{matrix}
  ;
end;

begin mrbayes;
  set autoclose=yes nowarn=yes;
  set seed=20260731 swapseed=20260731;
  lset rates=invgamma;
  prset aamodelpr=mixed;
  mcmcp
    ngen=1000000
    nruns=2
    nchains=4
    temp=0.2
    samplefreq=100
    printfreq=1000
    diagnfreq=5000
    relburnin=yes
    burninfrac=0.25
    savebrlens=yes
    filename={prefix};
  mcmc;
  sump relburnin=yes burninfrac=0.25;
  sumt contype=allcompat relburnin=yes burninfrac=0.25;
end;
"""
    output_nexus.parent.mkdir(parents=True, exist_ok=True)
    output_validation.parent.mkdir(parents=True, exist_ok=True)
    output_nexus.write_text(nexus, encoding="utf-8", newline="\n")
    output_validation.write_text(
        "\n".join(
            [
                f"sequence_count\t{ntax}",
                f"alignment_length\t{nchar}",
                "datatype\tprotein",
                "rates\tinvgamma",
                "aamodelpr\tmixed",
                "ngen\t1000000",
                "nruns\t2",
                "nchains_per_run\t4",
                "heating_parameter\t0.2",
                "samplefreq\t100",
                "burnin_fraction\t0.25",
                "seed\t20260731",
                "swap_seed\t20260731",
                f"alignment_sha256\t{hashlib.sha256(input_fasta.read_bytes()).hexdigest()}",
                f"nexus_sha256\t{hashlib.sha256(nexus.encode()).hexdigest()}",
            ]
        ) + "\n",
        encoding="utf-8",
        newline="\n",
    )


if __name__ == "__main__":
    main()
