#!/usr/bin/env python3
"""Build one CAP3/hybrid image with references, omitting genome FASTA sequences."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def genome_fasta(relative):
    return 'FASTA' in relative.parts and relative.name.lower().endswith(
        ('.fa', '.fasta', '.fna', '.fa.gz', '.fasta.gz', '.fna.gz'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-root', required=True, type=Path,
                        help='CICERO reference root containing Homo_sapiens/')
    parser.add_argument('--tag', default='cicero:local')
    parser.add_argument('--platform', default='linux/amd64')
    args = parser.parse_args()
    reference = args.reference_root.resolve()
    repo = Path(__file__).resolve().parents[1]
    if not (reference / 'Homo_sapiens/GRCh38_no_alt').is_dir():
        parser.error('Expected Homo_sapiens/GRCh38_no_alt beneath --reference-root')
    files, omitted = [], []
    with tempfile.TemporaryDirectory(prefix='cicero-reference-') as temporary:
        context = Path(temporary)
        for source in sorted(reference.rglob('*')):
            if not source.is_file():
                continue
            relative = source.relative_to(reference)
            if genome_fasta(relative):
                omitted.append(dict(path=str(relative), bytes=source.stat().st_size))
                continue
            destination = context / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
            digest = hashlib.sha256()
            with destination.open('rb') as handle:
                for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b''):
                    digest.update(chunk)
            files.append(dict(path=str(relative), bytes=destination.stat().st_size,
                              sha256=digest.hexdigest()))
        if not files or not omitted:
            raise RuntimeError('Expected reference resources and at least one omitted genome FASTA')
        manifest = dict(files=files, omitted_genome_fasta=omitted,
                        total_resource_bytes=sum(f['bytes'] for f in files))
        (context / 'REFERENCE_MANIFEST.json').write_text(json.dumps(manifest, indent=2) + '\n')
        print('Including %d resources (%d bytes); omitting %d genome FASTA files.' % (
            len(files), manifest['total_resource_bytes'], len(omitted)), flush=True)
        subprocess.run(['docker', 'build', '--platform', args.platform, '--progress', 'plain',
                        '--build-context', 'cicero-reference=' + str(context),
                        '--tag', args.tag, str(repo)], check=True)


if __name__ == '__main__':
    main()
