#!/usr/bin/env python3
"""Resolve one identically named mitochondrial sequence in alignment and FASTA."""
import argparse
from pathlib import Path

ALIASES = ('chrM', 'MT', 'M', 'chrMT')


def alignment_contigs(header):
    result = {}
    for line in header.splitlines():
        if not line.startswith('@SQ\t'):
            continue
        fields = dict(field.split(':', 1) for field in line.split('\t')[1:] if ':' in field)
        name = fields.get('SN')
        if not name or name in result:
            raise ValueError(f'Invalid or duplicate alignment contig: {name!r}')
        try:
            length = int(fields['LN'])
        except (KeyError, ValueError) as exc:
            raise ValueError(f'Invalid alignment length for {name!r}') from exc
        if length <= 0:
            raise ValueError(f'Invalid alignment length for {name!r}: {length}')
        result[name] = length
    return result


def reference_contigs(fai):
    result = {}
    for line in fai.splitlines():
        fields = line.split('\t')
        if len(fields) < 2 or not fields[0] or fields[0] in result:
            raise ValueError('Invalid or duplicate reference FASTA index entry')
        try:
            length = int(fields[1])
        except ValueError as exc:
            raise ValueError(f'Invalid reference length for {fields[0]!r}') from exc
        if length <= 0:
            raise ValueError(f'Invalid reference length for {fields[0]!r}: {length}')
        result[fields[0]] = length
    return result


def resolve_contig(alignment, reference, preferred):
    if not alignment or not reference:
        raise ValueError('Cannot resolve mitochondrial contig: alignment header or reference index is empty')
    preferred = preferred.strip()
    if not preferred:
        raise ValueError('Configured mitochondrial contig is empty')
    if preferred in alignment and preferred in reference:
        selected = preferred
    else:
        shared = [name for name in ALIASES if name in alignment and name in reference]
        if not shared:
            candidates = tuple(dict.fromkeys((preferred, *ALIASES)))
            bam_names = ','.join(name for name in candidates if name in alignment) or '(none)'
            ref_names = ','.join(name for name in candidates if name in reference) or '(none)'
            raise ValueError(f'No identically named mitochondrial contig in alignment and reference; alignment={bam_names}; reference={ref_names}')
        if len(shared) > 1:
            raise ValueError(f'Ambiguous mitochondrial contigs shared by alignment and reference: {",".join(shared)}; set --mito_contig to the intended name')
        selected = shared[0]
    if alignment[selected] != reference[selected]:
        raise ValueError(f'Mitochondrial contig {selected!r} length mismatch: alignment={alignment[selected]}, reference={reference[selected]}')
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--header', required=True)
    parser.add_argument('--fai', required=True)
    parser.add_argument('--preferred', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    try:
        selected = resolve_contig(alignment_contigs(Path(args.header).read_text()), reference_contigs(Path(args.fai).read_text()), args.preferred)
    except ValueError as exc:
        parser.exit(2, f'Mitochondrial contig resolution failed: {exc}\n')
    Path(args.output).write_text(selected + '\n')


if __name__ == '__main__':
    main()
