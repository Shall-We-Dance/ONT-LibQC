"""The public parameter allowlist. Paths, commands and resource limits are operator-only."""
import math, re
from typing import Literal
from pydantic import BaseModel, ConfigDict, Field, field_validator
from email_validator import validate_email, EmailNotValidError
from .structure import LibraryStructure, structure_catalog
from .mappers import RNA_ASSAYS, resolve_mapper, microc_bwa_mapper

# label, default, minimum, maximum, numeric kind, UI group
PARAMS = {
 'mapq': ('Minimum mapping quality',20,0,60,'int','Alignment'),
 'minimum_raw_reads': ('Minimum raw reads',500,1,1000000,'int','QC evidence'),
 'minimum_complete_units': ('Minimum complete units',200,1,1000000,'int','QC evidence'),
 'microc_leg_length': ('Micro-C leg length (bp)',100,30,1000,'int','Micro-C'),
 'microc_minimum_contacts': ('Minimum contacts',200,1,1000000,'int','Micro-C'),
 'microc_short_inward_bp': ('Short inward contact limit (bp)',200,0,10000,'int','Micro-C'),
 'microc_minimum_query_coverage': ('Minimum leg coverage',0.8,0.1,1,'float','Micro-C'),
 'microc_long_range_cis_min_bp': ('Long-range cis distance (bp)',10000,1,10000000,'int','Micro-C'),
 'ligation_minimum_segment_bp': ('Minimum ligation segment (bp)',40,20,1000,'int','Micro-C'),
 'ligation_minimum_query_coverage': ('Ligation query coverage',0.8,0.1,1,'float','Micro-C'),
 'ligation_maximum_query_gap': ('Maximum ligation gap (bp)',30,0,1000,'int','Micro-C'),
 'adapter_dimer_max_bp': ('Adapter dimer insert limit (bp)',10,0,100,'int','Library structure'),
 'ultrashort_insert_max_bp': ('Ultrashort insert limit (bp)',50,1,500,'int','Library structure'),
 'adapter_dimer_raw_min_bp': ('Adapter dimer raw minimum (bp)',120,1,1000,'int','Library structure'),
 'adapter_dimer_raw_max_bp': ('Adapter dimer raw maximum (bp)',170,1,2000,'int','Library structure'),
 'adapter_dimer_template_identity': ('Adapter dimer template identity',0.8,0.1,1,'float','Library structure'),
 'single_index_pair_fraction': ('Single index pair fraction',0.9,0.5,1,'float','Index discovery'),
 'minimum_index_informative_units': ('Minimum informative index units',20,1,10000,'int','Index discovery'),
 'minimum_index_cluster_units': ('Minimum index cluster units',20,1,10000,'int','Index discovery'),
 'minimum_index_cluster_fraction': ('Minimum index cluster fraction',0.01,0.001,1,'float','Index discovery'),
 'index_variant_max_edit': ('Index variant maximum edit distance',2,0,3,'int','Index discovery'),
 'index_variant_dominance_ratio': ('Index variant dominance ratio',5,1,100,'float','Index discovery'),
 'annotation_promoter_window_bp': ('Promoter window (bp)',2000,100,10000,'int','Chromatin'),
 'gene_profile_upstream_bp': ('Gene profile upstream (bp)',5000,100,20000,'int','Chromatin'),
 'gene_profile_downstream_bp': ('Gene profile downstream (bp)',5000,100,20000,'int','Chromatin'),
 'gene_profile_body_bp': ('Scaled gene body (bp)',5000,100,20000,'int','Chromatin'),
 'gene_profile_bin_size': ('Gene profile bin size (bp)',100,25,1000,'int','Chromatin'),
 'karyotype_bins_per_longest_chromosome': ('Karyotype bins',250,50,1000,'int','Chromatin'),
 'karyotype_gene_window_bp': ('Karyotype gene window (bp)',250000,1000,1000000,'int','Chromatin'),
 'collision_qc_bin_size': ('Collision O/E bin size (bp)',10000,1000,1000000,'int','Chromatin'),
 'size_trace_max_bp': ('Size plot maximum (bp)',2000,200,20000,'int','Plots'),
 'size_trace_bandwidth': ('Size plot bandwidth',0.045,0.01,0.5,'float','Plots'),
}
RANGES = {
 'raw_reads': {'min':500,'warning_min':250},
 'mean_read_q': None,
 'complete_read_rate': {'min':0.5,'max':1.,'warning_min':0.3,'type':'percent'},
 'adapter_dimer_rate': {'min':0.,'max':0.05,'warning_max':0.1,'type':'percent'},
 'primary_mapping_rate': {'min':0.5,'max':1.,'warning_min':0.3,'type':'percent'},
 'usable_fragment_rate': {'min':0.3,'max':1.,'warning_min':0.15,'type':'percent'},
 'mitochondrial_fraction': {'min':0.,'max':0.2,'warning_max':0.4,'type':'percent'},
 'both_legs_mapping_rate': {'min':0.5,'max':1.,'warning_min':0.3,'type':'percent'},
 'cis_ratio':None,'valid_contact_rate':None,'long_range_cis_fraction':None,
}
SAFE_NAME = r'[A-Za-z][A-Za-z0-9_-]{0,47}'

class StrictModel(BaseModel):
    model_config = ConfigDict(extra='forbid')

class IndexPair(StrictModel):
    name: str = Field(pattern='^'+SAFE_NAME+'$', max_length=48)
    i5: str = Field(pattern=r'^[ACGT]{4,24}$')
    i7: str = Field(pattern=r'^[ACGT]{4,24}$')

# Web image ships separately from the workflow. Keep these form defaults in
# sync with the standalone classifier via the preset parity test.
RNA_LENGTHS = {
    'hg38': ('24-32', '20-22'), 'mm39': ('24-32', '20-22'), 'ARS_UCD2': ('24-32', '20-22'),
    'dm6': ('23-29', '21'), 'GRCz12ab': ('25-30', '20-22'), 'ce11': ('21', '22,26'),
    'TAIR10': ('', '21-22,24'), 'sacCer3': ('', ''),
}


def validate_lengths(spec):
    if not spec or not re.fullmatch(r'[0-9]{2}(?:-[0-9]{2})?(?:,[0-9]{2}(?:-[0-9]{2})?)*', spec):
        raise ValueError('Use lengths such as 21, 23-29 or 22,26')
    result = set()
    for item in spec.split(','):
        bounds = list(map(int, item.split('-')))
        if not 18 <= bounds[0] <= bounds[-1] <= 35:
            raise ValueError('Small RNA lengths must be ordered within 18–35 nt')
        result.update(range(bounds[0], bounds[-1] + 1))
    return result


class Options(StrictModel):
    sample: str = Field(pattern='^'+SAFE_NAME+'$', max_length=48)
    assay: Literal['chromatin','microc','rnaseq','scrna']
    motif_analysis: Literal['auto', 'on', 'off'] = 'auto'
    small_rna: Literal['auto', 'on', 'off'] = 'auto'
    small_rna_mapper: Literal['bowtie2', 'starlong'] = 'bowtie2'
    reference: str = Field(pattern=r'^[a-zA-Z0-9_-]{1,32}$')
    mixed_references: list[str] = Field(default_factory=list, max_length=8)
    mapper: Literal['auto','bowtie2','bwa-mem2','bwa-mem','minimap2','starlong'] = 'auto'
    spike_in: bool = True
    declared_spike_in: bool = False
    mycoplasma: bool = True
    custom_regions: bool = False
    regions_label: str = Field(default='Uploaded regions',pattern=r'^[A-Za-z0-9 _().-]{1,80}$')
    regions_filename: str | None = Field(default=None, max_length=180, pattern=r'^[^/\\\x00-\x1f\x7f]{1,180}$')
    regions_mode: Literal['auto','reference_point','region'] = 'auto'
    regions_assembly: str | None = Field(default=None,pattern=r'^[A-Za-z0-9_.-]{1,32}$')
    library_structure: LibraryStructure = Field(default_factory=LibraryStructure)
    index_pairs: list[IndexPair] = Field(default_factory=list,max_length=96)
    params: dict[str,float|int] = Field(default_factory=dict)
    qc_reference_ranges: dict[str,dict[str,float]|None] = Field(default_factory=dict)
    pirna_lengths: str | None = Field(default=None, max_length=60)
    sirna_lengths: str | None = Field(default=None, max_length=60)
    primary_chromosomes: list[str] | None = Field(default=None,max_length=64)
    screen_minimum_reads: int = Field(default=500,ge=1,le=1000000)
    spike_minimum_aligned_bp: int = Field(default=80,ge=20,le=1000)
    spike_minimum_query_coverage: float = Field(default=0.8,ge=0.1,le=1)
    spike_minimum_identity: float = Field(default=0.85,ge=0.1,le=1)

    @field_validator('params')
    @classmethod
    def parameter_allowlist(cls, values):
        for k,v in values.items():
            if k not in PARAMS: raise ValueError('Unsupported parameter: '+k)
            _,_,lo,hi,kind,_ = PARAMS[k]
            if isinstance(v,bool) or not math.isfinite(v) or not lo <= v <= hi:
                raise ValueError(f'{k} must be between {lo} and {hi}')
            if kind == 'int' and v != int(v): raise ValueError(k+' must be an integer')
            values[k] = int(v) if kind == 'int' else float(v)
        full = {k:v[1] for k,v in PARAMS.items()} | values
        if full['adapter_dimer_raw_min_bp'] > full['adapter_dimer_raw_max_bp']:
            raise ValueError('Adapter dimer minimum exceeds maximum')
        if full['adapter_dimer_max_bp'] > full['ultrashort_insert_max_bp']:
            raise ValueError('Adapter dimer limit exceeds ultrashort insert limit')
        size = full['gene_profile_bin_size']
        for k in ['gene_profile_upstream_bp','gene_profile_downstream_bp','gene_profile_body_bp']:
            if full[k] % size: raise ValueError(k+' must be a multiple of gene_profile_bin_size')
        return values

    @field_validator('qc_reference_ranges')
    @classmethod
    def range_allowlist(cls, values):
        for k,limits in values.items():
            if k not in RANGES: raise ValueError('Unsupported QC range: '+k)
            if limits is None: continue
            maximum = 10000000 if k == 'raw_reads' else 60 if k == 'mean_read_q' else 1
            for name,number in limits.items():
                if name not in {'min','max','warning_min','warning_max'} or not math.isfinite(number) or not 0<=number<=maximum:
                    raise ValueError('Invalid cutoff for '+k)
            if limits.get('min',0)>limits.get('max',maximum): raise ValueError('Minimum cutoff exceeds maximum')
            if limits.get('warning_min',0)>limits.get('min',maximum): raise ValueError('Warning minimum exceeds pass minimum')
            if limits.get('warning_max',maximum)<limits.get('max',0): raise ValueError('Warning maximum is below pass maximum')
        return values

    def reference_options(self):
        return [self.model_copy(update={'reference': key, 'mixed_references': []})
                for key in self.mixed_references]

    def check_catalog(self, catalog, *, require_regions_confirmation=False):
        refs = {r['id']:r for r in catalog['references']}
        ref = refs.get(self.reference)
        if not ref: raise ValueError('Reference is unavailable')
        if self.mixed_references:
            keys = self.mixed_references
            if len(set(keys)) != len(keys) or len(keys) < 2 or keys[0] != self.reference:
                raise ValueError('Choose at least two distinct genomes for a mixed library')
            if self.assay == 'scrna':
                raise ValueError('Choose one reference for Single cell')
            if self.custom_regions or self.primary_chromosomes is not None or self.mapper != 'auto':
                raise ValueError('Mixed libraries use the default mapper and chromosomes for each genome')
            if self.pirna_lengths is not None or self.sirna_lengths is not None:
                raise ValueError('Mixed libraries use the small RNA lengths for each genome')
            for key in keys:
                if not re.fullmatch(r'[A-Za-z0-9_-]{1,32}', key) or 'bowtie2' not in refs.get(key, {}).get('mappers', []):
                    raise ValueError('Choose genomes with a Bowtie2 index for competitive screening')
            for field in ('mycoplasma', 'spike_in'):
                if field not in self.model_fields_set:
                    setattr(self, field, all(refs[k].get(field) for k in keys))
            for choice in self.reference_options():
                choice.check_catalog(catalog)
        if self.small_rna_mapper != 'bowtie2' and (self.assay != 'rnaseq' or self.small_rna == 'off'):
            raise ValueError('Enable small RNA screening to choose its aligner')
        if self.assay != 'rnaseq' and (self.motif_analysis != 'auto' or self.small_rna != 'auto'):
            raise ValueError('Motif analysis and small RNA screening require RNA')
        if self.pirna_lengths is not None or self.sirna_lengths is not None:
            if self.small_rna == 'off':
                raise ValueError('Enable small RNA screening to customize lengths')
            if self.assay != 'rnaseq':
                raise ValueError('Small RNA lengths require RNA-seq')
            pi, si = RNA_LENGTHS.get(self.reference, ('23-32', '20-22'))
            if not pi and self.pirna_lengths is not None:
                raise ValueError('piRNA is disabled for this reference')
            p = validate_lengths(self.pirna_lengths) if self.pirna_lengths is not None else validate_lengths(pi) if pi else set()
            s = validate_lengths(self.sirna_lengths) if self.sirna_lengths is not None else validate_lengths(si) if si else set()
            if p & s:
                raise ValueError('piRNA and siRNA lengths must not overlap')
        if self.assay == 'scrna':
            if not ref.get('scrna_ready'):
                raise ValueError('scRNA-seq (Beta) is unavailable for this reference')
            # The single-cell workflow detects its layout from the reads.
            if self.library_structure.mode != 'auto' or self.index_pairs:
                raise ValueError('scRNA-seq requires automatic library structure and index detection')
            if self.primary_chromosomes is not None or self.qc_reference_ranges or self.params.keys() - {'mapq'}:
                raise ValueError('scRNA-seq only supports the minimum mapping quality parameter')
            if self.declared_spike_in:
                raise ValueError('Intentional spike-in is unavailable for scRNA-seq')
            for field in ('screen_minimum_reads', 'spike_minimum_aligned_bp', 'spike_minimum_query_coverage', 'spike_minimum_identity'):
                if getattr(self, field) != Options.model_fields[field].default:
                    raise ValueError('DNA screen settings are unavailable for scRNA-seq')
        elif self.assay in RNA_ASSAYS:
            if not ref.get('rna_ready', False):
                raise ValueError('RNA beta is unavailable for this reference')
        elif not ref['ready']:
            raise ValueError('Reference is unavailable')
        mapper = resolve_mapper(self.mapper,self.assay,ref)
        if ((self.assay in RNA_ASSAYS and mapper != 'starlong')
                or (self.assay not in RNA_ASSAYS and mapper == 'starlong')
                or mapper not in ref['mappers'] or (self.assay=='microc' and mapper=='bowtie2')):
            raise ValueError('Mapper is unavailable for this assay/reference')
        if self.assay=='microc' and microc_bwa_mapper(mapper,ref) not in ref['mappers']:
            raise ValueError('Micro-C auxiliary mapper is unavailable for this reference')
        # Apply defaults only where a prepared panel exists. Explicit requests
        # still fail clearly when a reference cannot support the requested screen.
        for field, label in (('mycoplasma', 'Mycoplasma'), ('spike_in', 'Spike-in')):
            if getattr(self, field) and (self.assay == 'scrna' or not ref[field]):
                if field in self.model_fields_set:
                    raise ValueError(label + ' reference is unavailable')
                setattr(self, field, False)
        if self.custom_regions and self.assay!='chromatin': raise ValueError('Custom regions require a chromatin library')
        # Require confirmation for new submissions while retaining queued legacy jobs.
        if self.custom_regions and (require_regions_confirmation or self.regions_assembly is not None):
            assembly=ref.get('assembly',self.reference)
            if self.regions_assembly!=assembly: raise ValueError(f'Confirm that the BED uses {assembly} coordinates')
        if self.primary_chromosomes is not None:
            if not self.primary_chromosomes or not set(self.primary_chromosomes)<=set(ref['chromosomes']):
                raise ValueError('Choose chromosomes from the selected reference')
        names=[p.name for p in self.index_pairs]; pairs=[(p.i5,p.i7) for p in self.index_pairs]
        if len(set(names))!=len(names) or len(set(pairs))!=len(pairs): raise ValueError('Index pair names and pairs must be unique')
        for pair in self.index_pairs:
            for index in ('i5', 'i7'):
                length = getattr(self.library_structure, index + '_length')
                if length is not None and len(getattr(pair, index)) != length:
                    raise ValueError(f'{index} in expected index pairs must match its configured length')
        return self

class UploadMetadata(StrictModel):
    """Fields retained when an admitted job is transferred to a compute worker."""
    email: str = Field(default='',max_length=254)
    filename: str = Field(min_length=1,max_length=180)
    size: int = Field(gt=0)
    options: Options

    @field_validator('email',mode='before')
    @classmethod
    def email_address(cls,v):
        if v is None:return ''
        if not isinstance(v,str):raise ValueError('Enter a valid email address or leave it blank')
        v=v.strip()
        if not v:return ''
        try: return validate_email(v,check_deliverability=False,allow_smtputf8=False).normalized
        except EmailNotValidError as e: raise ValueError('Enter a valid email address or leave it blank') from e

    @field_validator('filename')
    @classmethod
    def filename_only(cls,v):
        if not v.lower().endswith(('.fastq','.fq','.fastq.gz','.fq.gz')):
            raise ValueError('Choose a .fastq, .fq, .fastq.gz or .fq.gz file. POD5 and FAST5 must be basecalled first; changing the extension does not convert the file to FASTQ')
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_. -]*\.(?:fastq|fq)(?:\.gz)?',v,re.I|re.ASCII):
            raise ValueError('Rename the file before uploading: start with an English letter or number and use only English letters, numbers, spaces, dots, hyphens (-) or underscores (_). Parentheses such as (1) are not allowed; rename sample(1).fastq to sample_1.fastq')
        return v

class Submission(UploadMetadata):
    consent: Literal[True]
    data_policy_acknowledged: bool = Field(strict=True)
    submission_key: str = Field(default='',max_length=128)
    website: str = Field(default='',max_length=100)

    @field_validator('data_policy_acknowledged')
    @classmethod
    def acknowledge_data_policy(cls, value):
        if value is not True:
            raise ValueError('Confirm that this submission contains no human patient data or other sensitive personal data')
        return value

class BatchSubmission(StrictModel):
    # The configured limit can be adjusted up to this defensive parsing ceiling.
    files: list[Submission] = Field(min_length=1, max_length=64)

def schema_payload():
    return {'small_rna_lengths': RNA_LENGTHS, 'params':[{ 'key':k,'label':v[0],'default':v[1],'min':v[2],'max':v[3],'kind':v[4],'group':v[5]} for k,v in PARAMS.items()],
            'ranges':RANGES,'rna_descriptive_ranges':['primary_mapping_rate','usable_fragment_rate','mitochondrial_fraction'],
            'assays':[{'id':'chromatin','label':'Chromatin','beta':False},{'id':'microc','label':'Micro-C','beta':False},
                      {'id':'rnaseq','label':'RNA','beta':True},
                      {'id':'scrna','label':'Single cell','beta':True}],
            'metric_profile':'ont_native','library_structure':structure_catalog()}
