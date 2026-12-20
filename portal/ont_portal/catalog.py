"""Operator-owned reference catalog and read-only container mounts."""
import copy, json, re, struct
from pathlib import Path
from .mappers import RNA_ASSAYS, resolve_mapper, microc_bwa_mapper, microc_default
from .star_resources import star_ready, star_memory_bytes
from . import scrna_catalog

BT2_PARTS=('1','2','3','4','rev.1','rev.2')
def bt2_files(prefix):
    if prefix:
        for suffix in ('bt2','bt2l'):
            paths = [Path(f'{prefix}.{part}.{suffix}') for part in BT2_PARTS]
            if all(path.is_file() for path in paths):
                return paths
    return []

def bt2_ready(prefix):
    return bool(bt2_files(prefix))
def bwa_ready(prefix):
    return bool(prefix and all(Path(str(prefix)+'.'+part).is_file() for part in ('0123','amb','ann','bwt.2bit.64','pac')))
def bwa_mem_ready(prefix):
    if not prefix or not all(Path(str(prefix)+'.'+part).is_file() for part in ('amb','ann','bwt','pac','sa')):
        return False
    try:
        length=int(Path(str(prefix)+'.ann').read_text().split()[0])
        with Path(str(prefix)+'.bwt').open('rb') as source: header=source.read(40)
        with Path(str(prefix)+'.sa').open('rb') as source: sa=source.read(56)
        return (length>0 and len(header)==40 and len(sa)==56 and header==sa[:40]
                and struct.unpack('<5Q',header)[4]==2*length
                and struct.unpack('<7Q',sa)[6]==2*length
                and struct.unpack('<7Q',sa)[5]>0
                and Path(str(prefix)+'.sa').stat().st_size==56+(2*length//struct.unpack('<7Q',sa)[5])*8
                and Path(str(prefix)+'.pac').stat().st_size==length//4+2)
    except (OSError,ValueError,IndexError,struct.error):return False
def minimap_ready(value):
    if not value:return False
    try:
        with Path(value).open('rb') as source:header=source.read(24)
        if len(header)!=24 or header[:4]!=b'MMI\x02':return False
        window,kmer,buckets,sequences,flags=struct.unpack('<5I',header[4:])
        return window==5 and kmer==9 and 0<buckets<=30 and sequences>0 and flags==0 and Path(value).stat().st_size>24
    except OSError:return False

def public_catalog(catalog):
    result=[]
    extended = bool(scrna_catalog.extended_barcodes(catalog.get('scrna_barcodes')))
    barcode_ready = scrna_catalog.barcodes_ready(catalog.get('scrna_barcodes'))
    for key,r in catalog['references'].items():
        sizes=Path(r['chrom_sizes'])
        chromosomes=[line.split()[0] for line in sizes.read_text().splitlines() if line.strip()] if sizes.is_file() else []
        mappers=['minimap2'] if minimap_ready(r.get('minimap2_index')) else []
        if bt2_ready(r.get('bowtie2_index')): mappers.append('bowtie2')
        if bwa_ready(r.get('bwa_mem2_index')): mappers.append('bwa-mem2')
        if bwa_mem_ready(r.get('bwa_index')): mappers.append('bwa-mem')
        if star_ready(r.get('star_index')): mappers.append('starlong')
        mappers=[m for m in mappers if m not in r.get('disabled_mappers',[])]
        spike=r.get('spike_in',{})
        if spike.get('mode')=='auto':
            manifest=Path(spike['database_manifest'])
            db=json.loads(manifest.read_text()) if manifest.is_file() else {}
            h=db.get('host_indexes',{}).get(key,{})
            spike_ready=bt2_ready(h.get('index')) and Path(h.get('contigs','/missing')).is_file()
        else: spike_ready=bt2_ready(spike.get('combined_bowtie2_index'))
        base_ready=all(Path(r.get(k,'/missing')).is_file() for k in ('fasta','chrom_sizes','annotation'))
        dna_ready=base_ready and 'bowtie2' in mappers and any(m in mappers for m in ('bwa-mem2','bwa-mem'))
        rna_ready=base_ready and 'starlong' in mappers
        scrna_ready=rna_ready and barcode_ready and scrna_catalog.reference_ready(key,r)
        result.append({'id':key,'label':r.get('label',key),'assembly':r.get('assembly',key),
            'ready':dna_ready,'rna_ready':rna_ready,'scrna_ready':scrna_ready,
            'single_cell_auto':scrna_ready and extended and 'bowtie2' in mappers,
            'assays':(['chromatin','microc'] if dna_ready else [])+(['rnaseq'] if rna_ready else [])+(['scrna'] if scrna_ready else []),
            'microc_mapper':microc_default(dict(r,mappers=mappers)),
            'availability_note':r.get('availability_note',''),
            'mappers':mappers,'mycoplasma':bt2_ready(r.get('mycoplasma_index')),'spike_in':spike_ready,
            'chromosomes':chromosomes,'primary_chromosomes':r['primary_chromosomes']})
    return {'references':result}

class ReferenceMounts:
    def __init__(self):
        self.parents = {}
        self.exact = {}
    def bind(self, source, destination):
        path = Path(source).resolve(strict=True)
        if not path.is_file():
            raise ValueError('Expected a regular reference file')
        self.exact[destination] = path
        return destination
    def path(self,value,prefix=False):
        p=Path(value).absolute()
        # Prefixes need not exist, but their parent must be a real directory.
        parent=p.parent.resolve()
        if not parent.is_dir() or parent==Path('/') or not re.fullmatch(r'[A-Za-z0-9_.-]+',p.name):
            raise ValueError('Unsupported operator reference path')
        # Resolve file symlinks before mounting their directory.
        if p.is_symlink() and not prefix: p=p.resolve();parent=p.parent
        if parent not in self.parents: self.parents[parent]='/refs/r'+str(len(self.parents))
        return self.parents[parent]+'/'+p.name
    def arguments(self):
        args=[]
        bindings = list(self.parents.items())
        bindings.extend((source, dest) for dest, source in self.exact.items())
        for source,dest in bindings:
            if ',' in str(source): raise ValueError('Commas are not supported in reference directory paths')
            args+=['--mount',f'type=bind,src={source},dst={dest},readonly']
        return args

def job_config(options,catalog,jobdir,cores):
    mounts = ReferenceMounts()
    if not options.mixed_references:
        return _config(options, catalog, jobdir, cores, mounts), mounts
    configs = {}
    for choice in options.reference_options():
        configs[choice.reference] = _config(choice, catalog, jobdir, cores, mounts, choice.reference)
    cfg = configs[options.reference]
    cfg['references'] = {k: v['references'][k] for k, v in configs.items()}
    cfg['mixed_references'] = {k: {'mapper': v['samples'][options.sample]['mapper'],
                                   'spike_in': v['spike_in']} for k, v in configs.items()}
    # Use the selected competitors even on installations with no general species panel.
    cfg['species_composition'] = {'indexes': {k: ref['bowtie2_index'] for k, ref in cfg['references'].items()},
                                  **{k: v for k, v in cfg.get('species_composition', {}).items() if k != 'indexes'}}
    return cfg, mounts


def _config(options, catalog, jobdir, cores, mounts, namespace=''):
    from .schema import PARAMS, RANGES
    ref=copy.deepcopy(catalog['references'][options.reference])
    species = catalog.get('species_composition') or {}
    if 'random_match_rate' in species:
        rate = float(species['random_match_rate'])
        if not 0 < rate < 1:
            raise ValueError('random_match_rate must be between 0 and 1')
        species = dict(species, random_match_rate=rate)
        catalog = dict(catalog, species_composition=species)
    if options.assay == 'scrna':
        if 'starlong' in ref.get('disabled_mappers', []) or not star_ready(ref.get('star_index')):
            raise ValueError('Single-cell RNA requires an available STARlong index')
        resources = scrna_catalog.job_resources(options.reference,ref,catalog,jobdir,mounts,bt2_files)
        return {'default_reference': options.reference, 'output_dir': '.work', 'report_dir': 'report',
                'scrna': resources}
    reference={k:mounts.path(ref[k],prefix=k.endswith('_index')) for k in ('fasta','chrom_sizes','annotation','te_bed','bowtie2_index','bwa_mem2_index','bwa_index') if ref.get(k)}
    if ref.get('te_source'):reference['te_source']=ref['te_source']
    mapper=resolve_mapper(options.mapper,options.assay,ref)
    reference['microc_mapper']=microc_bwa_mapper(mapper,ref)
    reference.update(assembly=ref.get('assembly',options.reference),primary_chromosomes=options.primary_chromosomes or ref['primary_chromosomes'])
    if mapper=='starlong':
        if options.assay == 'rnaseq' and options.small_rna != 'off':
            # Generic small RNA resources; any missing one only removes its classes from the report.
            mirbase = ref.get('mirbase_mature') or catalog.get('small_rna', {}).get('mirbase_mature')
            repeats = ref.get('small_rna_repeatmasker') or ref.get('repeatmasker')
            for key, value, name in (('repeatmasker', repeats, 'repeatmasker'),
                                     ('mirbase_mature', mirbase, 'mature')):
                if value:
                    suffix = ''.join(Path(value).suffixes[-2:]) if str(value).endswith('.gz') else Path(value).suffix
                    folder = f'/refs/small-rna/{namespace}' if namespace else '/refs/small-rna'
                    reference[key] = mounts.bind(value, f'{folder}/{name}{suffix}')
            if ref.get('small_rna_mirbase_species'):
                reference['small_rna_mirbase_species'] = str(ref['small_rna_mirbase_species'])
            if 'small_rna_pirna' in ref:
                mode = ref['small_rna_pirna']
                if not isinstance(mode, bool) and mode not in ('on', 'off', 'auto'):
                    raise ValueError('small_rna_pirna must be boolean, on, off or auto')
                reference['small_rna_pirna'] = mode
        reference['star_index']=mounts.path(ref['star_index'])
        reference['star_alignment_memory_bytes']=star_memory_bytes(ref)
    if options.mapper=='minimap2': reference['minimap2_index']=mounts.path(ref['minimap2_index'])
    if options.mycoplasma: reference['mycoplasma_index']=mounts.path(ref['mycoplasma_index'],prefix=True)
    spike={'enabled':options.spike_in,'minimum_screened_reads':options.screen_minimum_reads,
        'minimum_aligned_bp':options.spike_minimum_aligned_bp,'minimum_query_coverage':options.spike_minimum_query_coverage,
        'minimum_identity':options.spike_minimum_identity,'declared_spike_in':options.declared_spike_in}
    if options.spike_in:
        spec=ref['spike_in'];spike.update({k:v for k,v in spec.items() if k not in {'database_manifest','combined_bowtie2_index'}})
        if spec.get('mode')=='auto':
            db=json.loads(Path(spec['database_manifest']).read_text()); h=db['host_indexes'][options.reference]
            safe={'version':db.get('version','operator-panel'),'entries':[{k:e[k] for k in ('id','label','assembly','role') if k in e} for e in db['entries']],
                'host_indexes':{options.reference:{'index':mounts.path(h['index'],prefix=True),'contigs':mounts.path(h['contigs']),'excluded_candidates':h.get('excluded_candidates',[])}}}
            panel_name = f'spike-panel-{namespace}.json' if namespace else 'spike-panel.json'
            (jobdir/panel_name).write_text(json.dumps(safe,indent=2)+'\n')
            spike['database_manifest']='/job/' + panel_name
        else: spike['combined_bowtie2_index']=mounts.path(spec['combined_bowtie2_index'],prefix=True)
    sample={'fastq':['/job/input.fastq.gz'],'type':options.assay,'reference':options.reference,'index_pairs':[p.model_dump() for p in options.index_pairs]}
    sample['library_structure']=options.library_structure.model_dump()
    sample['mapper']=mapper
    if options.assay == 'rnaseq':
        sample.update(motif_analysis=options.motif_analysis, small_rna=options.small_rna)
        if options.small_rna != 'off':
            sample['small_rna_mapper'] = options.small_rna_mapper
        for key in ('pirna_lengths', 'sirna_lengths'):
            if getattr(options, key) is not None:
                sample[key] = getattr(options, key)
    if options.custom_regions:sample['custom_regions']={'bed':'/job/regions.bed','assembly':reference['assembly'],'label':options.regions_label,'mode':options.regions_mode,**({'bed_name':options.regions_filename} if options.regions_filename else {})}
    ranges=copy.deepcopy(RANGES)
    if options.assay in RNA_ASSAYS:
        for key in ('primary_mapping_rate','usable_fragment_rate','mitochondrial_fraction'):
            ranges[key]=None
    for k,v in options.qc_reference_ranges.items():
        ranges[k]=None if v is None else dict(v,**({'type':'percent'} if k not in {'raw_reads','mean_read_q'} else {}))
    params={k:v[1] for k,v in PARAMS.items()} | options.params
    params.update(alignment_threads=cores,gene_profile_threads=cores,gene_profile_sublibrary_threads=cores)
    cfg={'metric_profile':'ont_native','output_dir':'.work','report_dir':'report','default_reference':options.reference,
         'alignment':{'bwa_batch_bases':1000000,'samtools_sort_memory':'128M'},
         'references':{options.reference:reference},'samples':{options.sample:sample},'params':params,'qc_reference_ranges':ranges,
         'spike_in':spike,'mycoplasma_screen':{'enabled':options.mycoplasma,'minimum_screened_reads':options.screen_minimum_reads,
          'target_contig_regex':catalog.get('mycoplasma_regex','mycoplasma_target|mycoplasmopsis|mycoplasmoides|metamycoplasma|mesomycoplasma|acholeplasma|spiroplasma|ureaplasma|mollicutes')}}
    panel = species.get('indexes', {})
    if panel and not namespace:
        panel = {**panel, **{key: item['bowtie2_index'] for key, item in catalog['references'].items()
                            if bt2_ready(item.get('bowtie2_index'))}}
        cfg['species_composition'] = {'indexes': {key: mounts.path(prefix, prefix=True)
                                                 for key, prefix in panel.items()}}
    if 'random_match_rate' in species:
        cfg.setdefault('species_composition', {})['random_match_rate'] = species['random_match_rate']
    return cfg
