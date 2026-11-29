"""Python orchestration for annotation, frame checking and filtering/ranking."""
import gc
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import time
from . import annotation_pipeline, frame_pipeline, ranking
from .resources import ResourceBudget, cgroup_cpu_stats
from .alignments import assembly_configuration

STAGES = ('annotation', 'frame', 'ranking')


def run(args):
    ResourceBudget(args.threads, args.cache_bytes)
    first, last = STAGES.index(args.from_stage), STAGES.index(args.through_stage)
    if first > last:
        raise ValueError('The starting stage must precede the final stage')
    directory = Path(args.data_dir).resolve()
    directory.mkdir(parents=True, exist_ok=True)
    common = dict(genome_config=args.genome_config, threads=args.threads, force=args.force)
    configuration = dict(sample=args.sample, bam=str(Path(args.bam).resolve()),
                         genome_config=str(Path(args.genome_config).resolve()), read_length=args.read_length,
                         assembly_policy=assembly_configuration())
    metrics_path = directory / 'postprocess.metrics.json'
    previous = json.loads(metrics_path.read_text()) if first > 0 and metrics_path.exists() else {}
    old_stages = previous.get('stages', {}) if previous.get('configuration') == configuration else {}
    metrics = dict(backend='python-rust', configuration=configuration, threads=args.threads,
                   cache_bytes=args.cache_bytes, stages=old_stages, status='running')
    started = time.monotonic()
    for stage in STAGES[first:last + 1]:
        print('Starting ' + stage, flush=True)
        metrics['pending_stage'] = stage
        metrics_path.write_text(json.dumps(metrics, indent=2) + '\n')
        cpu_before = cgroup_cpu_stats()
        if stage == 'annotation':
            values = []
            for internal in (False, True):
                options = SimpleNamespace(**common, bam=args.bam, app_config=args.app_config, input=None,
                    output=str(directory), gene_info=args.gene_info or str(directory / (args.sample + '.gene_info.txt')),
                    sample=args.sample, read_length=args.read_length, junctions=None if internal else args.junctions,
                    cache_bytes=args.cache_bytes, temp_dir=args.temp_dir, group_distance=args.group_distance,
                    group_size=args.group_size, cluster=args.cluster, unpaired=args.unpaired, internal=internal,
                    all=args.all, dna=args.dna, keep_temp=args.keep_temp)
                values.append(annotation_pipeline.run(options))
                gc.collect()
            # Preserve legacy concatenation order. The frame reader skips the
            # repeated header exactly as DelimitedFile does.
            combined = directory / 'annotated.all.txt'
            with tempfile.NamedTemporaryFile(dir=directory, mode='wb', delete=False) as handle:
                temporary = Path(handle.name)
                for name in ('annotated.fusion.txt', 'annotated.internal.txt'):
                    handle.write((directory / name).read_bytes())
            temporary.replace(combined)
            metrics['stages'][stage] = dict(fusion=values[0], internal=values[1],
                wall_seconds=sum(v['wall_seconds'] for v in values),
                user_seconds=sum(v['user_seconds'] for v in values),
                system_seconds=sum(v['system_seconds'] for v in values))
        elif stage == 'frame':
            options = SimpleNamespace(**common, input=directory / 'annotated.all.txt', output=None,
                cache_bytes=args.cache_bytes, cache_dir=args.cache_dir, temp_dir=args.temp_dir,
                blat_min_score=args.blat_min_score)
            metrics['stages'][stage] = frame_pipeline.run(options)
        else:
            options = SimpleNamespace(input=directory / 'annotated.all.txt.frame.tab', output=directory / 'final_fusions.txt',
                genome_config=args.genome_config, threads=args.threads, read_length=args.read_length, min_ratio=args.min_ratio,
                homology_pairs=args.homology_pairs, common_mapping_counts=args.common_mapping_counts,
                homology_gene_map=args.homology_gene_map)
            metrics['stages'][stage] = ranking.run(options)
            final = directory / 'final_fusions.txt'
            with final.open() as handle:
                (directory / 'final_internal.txt').write_text(handle.readline())
        cpu_after = cgroup_cpu_stats()
        metrics['stages'][stage]['cgroup_cpu_delta'] = {key: cpu_after[key] - value for key, value in cpu_before.items() if key in cpu_after}
        gc.collect()
        metrics['invocation_wall_seconds'] = time.monotonic() - started
        metrics['wall_seconds'] = sum(value['wall_seconds'] for value in metrics['stages'].values())
        metrics['complete_through'] = stage
        metrics['status'] = 'complete' if stage == STAGES[last] else 'running'
        metrics.pop('pending_stage', None)
        metrics_path.write_text(json.dumps(metrics, indent=2) + '\n')
    return metrics
