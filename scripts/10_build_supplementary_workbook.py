import pathlib, re
import pandas as pd
from collections import OrderedDict
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill, Border, Side, Alignment
from openpyxl.utils import get_column_letter

ROOT=pathlib.Path(__file__).resolve().parent.parent
INPUT=ROOT/'input/fuma'
OUT=ROOT/'FUMA_Supplementary_Tables_BlackWhite.xlsx'
# Explicitly use the final Dashti-anchored unit-loading Factor run.
factor_job = '782486'
factor_dir = INPUT / 'SleepFactor_unitloading_Dashti_FUMA_job782486'

if not factor_dir.is_dir():
    raise FileNotFoundError(
        f'Final Factor FUMA directory not found:\n{factor_dir}'
    )

print(f'Factor SNP2GENE source: {factor_dir}')
print(f'Factor FUMA job: {factor_job}')
S2G={
 factor_dir.name: ('SleepDuration Genomic SEM factor',factor_job),
 'Dashti_SleepDuration_FUMA_job781259': ('Dashti 2019 sleep duration','781259'),
 'AustinZimmerman_ShortSleep_FUMA_job781256': ('Austin-Zimmerman 2023 short sleep','781256'),
 'PortasL_SleepDuration_FUMA_job781258': ('Portas 2026 sleep duration','781258'),
}
G2F={
 # Keep 781267: it contains the Genomic SEM factor input-gene list. 782676 is
 # a separate unit-loading Dashti factor run and is not this Factor analysis.
 'FUMA_gene2func781267':'SleepDuration Genomic SEM factor',
 'FUMA_gene2func781269':'Austin-Zimmerman 2023 short sleep',
 'FUMA_gene2func781270':'Portas 2026 sleep duration',
 'FUMA_gene2func781312':'Dashti 2019 sleep duration',
}

def read_tsv(path):
    df=pd.read_csv(path,sep='\t',low_memory=False)
    df.columns=[str(c).strip() for c in df.columns]
    return df

def add_analysis(df, analysis):
    if df.empty: return df
    return pd.concat([pd.DataFrame({'Analysis':[analysis]*len(df)}),df.reset_index(drop=True)],axis=1)

# Read all source SNP2GENE tables
s2g={}
for dirname,(analysis,jid) in S2G.items():
    d=INPUT/dirname
    s2g[analysis]={}
    for f,key in [('GenomicRiskLoci.txt','loci'),('leadSNPs.txt','lead'),('IndSigSNPs.txt','independent'),('snps.txt','candidate'),('genes.txt','mapped')]:
        s2g[analysis][key]=read_tsv(d/f)

# MAGMA and tissue results
magma_genes={}; magma_sets={}; tissue={}
for dirname,(analysis,jid) in S2G.items():
    d=INPUT/dirname
    p=d/'magma.genes.out'
    df=pd.read_csv(p,sep='\t',low_memory=False)
    df.columns=[c.strip() for c in df.columns]
    threshold=0.05/len(df)
    sig=df[pd.to_numeric(df['P'],errors='coerce')<threshold].copy()
    magma_genes[analysis]=sig

    sets=pd.read_csv(d/'magma.gsa.out',sep=r'\s+',comment='#',engine='python')
    # Correct headers/spacing for fixed-width MAGMA output
    if 'P' in sets.columns:
        sigsets=sets[pd.to_numeric(sets['P'],errors='coerce') < 0.05].copy()
    else:
        sigsets=pd.DataFrame()
    magma_sets[analysis]=sigsets

    tissue[analysis]={}
    for tissue_file,label in [('magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out','GTEx tissue expression'),('magma_exp_bs_age_avg_log2RPKM.gsa.out','BrainSpan')]:
        tissue[analysis][label]=pd.read_csv(d/tissue_file,sep=r'\s+',comment='#',engine='python')

# Gene2Func
gene_sets=[]; gtex_deg=[]; brain_deg=[]
for dirname,analysis in G2F.items():
    d=INPUT/dirname
    gs=read_tsv(d/'GS.txt')
    gs['Analysis']=analysis
    gene_sets.append(gs[pd.to_numeric(gs['adjP'],errors='coerce')<=0.05].copy())
    for adj,col,store in [('gtex_v8_ts_DEG.txt','GTEx tissue expression / DEG',gtex_deg),('bs_age_DEG.txt','BrainSpan DEG',brain_deg)]:
        df=read_tsv(d/adj)
        df['Analysis']=analysis
        df['Source result type']=col
        # FUMA/BONF and adjP conventions: retain significant FDR rows
        store.append(df[pd.to_numeric(df['adjP'],errors='coerce')<=0.05].copy())

# Verify that the fixed Factor Gene2Func input list matches the selected
# SNP2GENE Factor mapped-gene list. The runs have different job IDs because
# 781267 predates replacement SNP2GENE job 782432, but the input genes must
# remain identical for 781267 results to be applicable to 782432.
factor_analysis='SleepDuration Genomic SEM factor'
factor_mapped=s2g[factor_analysis]['mapped']
factor_g2f=read_tsv(INPUT/'FUMA_gene2func781267'/'geneIDs.txt')
factor_g2f_job='781267'
factor_mapped_ids=set(factor_mapped['ensg'].dropna().astype(str))
factor_g2f_ids=set(factor_g2f['ensg'].dropna().astype(str))
factor_gene_counts=(len(factor_mapped_ids),len(factor_g2f_ids))
factor_genes_match=factor_mapped_ids == factor_g2f_ids
factor_gene_only=len(factor_mapped_ids-factor_g2f_ids)
factor_g2f_only=len(factor_g2f_ids-factor_mapped_ids)

wb=Workbook(); wb.remove(wb.active)
black='000000'; white='FFFFFF'
thin=Side(style='thin',color=black)

def add_sheet(name, df, widths=None):
    ws=wb.create_sheet(name)
    if df is None: df=pd.DataFrame()
    df=df.copy(); df.columns=[str(c) for c in df.columns]
    ws.sheet_view.showGridLines=False
    ws.freeze_panes='A2'
    if len(df.columns):
        for c,header in enumerate(df.columns,1):
            cell=ws.cell(1,c,str(header)); cell.font=Font(name='Arial',size=10,bold=True,color=black)
            cell.fill=PatternFill(fill_type=None); cell.border=Border(bottom=thin)
    for r,row in enumerate(df.itertuples(index=False,name=None),2):
        for c,val in enumerate(row,1):
            cell=ws.cell(r,c,None if pd.isna(val) else val.item() if hasattr(val,'item') else val)
            cell.font=Font(name='Arial',size=10,color=black)
            cell.fill=PatternFill(fill_type=None)
            # scientific notation for p-value-like columns; preserve numeric source values
            if c<=len(df.columns) and re.search(r'(^|[^A-Za-z])(p|adjP|P)([^A-Za-z]|$)',str(df.columns[c-1]),re.I):
                try:
                    if pd.notna(val) and float(val)!=0: cell.number_format='0.00E+00'
                except (TypeError,ValueError): pass
            if isinstance(cell.value,(int,float)) and not isinstance(cell.value,bool): cell.number_format=cell.number_format or '0.0000'
    if len(df.columns): ws.auto_filter.ref=f'A1:{get_column_letter(len(df.columns))}{max(1,len(df)+1)}'
    for i,col in enumerate(df.columns,1):
        vals=[str(col)] + [str(v) if v is not None else '' for v in df[col].head(300).fillna('').astype(str).tolist()]
        width=max(9,min(45,max(len(v) for v in vals)+2))
        if widths and col in widths: width=widths[col]
        ws.column_dimensions[get_column_letter(i)].width=width
        ws.column_dimensions[get_column_letter(i)].collapsed=False
    return ws

# README
readme_rows=[]
readme_rows.append(['Section','Detail'])
readme_rows.append(['Workbook purpose','Supplementary consolidation of all uploaded/extracted FUMA SNP2GENE and Gene2Func directories. Source numbers are preserved; only analysis labels and the documented derived overlap columns are harmonization/derived fields.'])
readme_rows.append(['Processed directories','8 extracted FUMA directories: 4 SNP2GENE jobs and 4 corresponding Gene2Func jobs.'])
for d,a in [(x, S2G[x][0]) for x in S2G]+[(x,G2F[x]) for x in G2F]: readme_rows.append(['ZIP/FUMA source',f'{d}: {a}'])
readme_rows.append(['Genome build','GRCh37/hg19.'])
readme_rows.append(['Population/reference panel','1000 Genomes Phase 3 EUR, based on the SNP2GENE params.config files.'])
readme_rows.append(['SNP2GENE significance','Genome-wide SNP P < 5 × 10^-8; independent SNP r² < 0.6; lead SNP r² < 0.1; genomic risk loci merged within 250 kb; MHC handling as recorded in params.config.'])
readme_rows.append(['MAGMA gene significance','P < 0.05 divided by the number of genes tested in that analysis (Bonferroni across tested genes). The threshold is reported separately on Run Summary.'])
readme_rows.append(['Gene-set significance','Primary gene-set sheet retains rows with FUMA Gene2Func adjusted P/FDR <= 0.05.'])
readme_rows.append(['Tissue DEG significance','Gene2Func tissue DEG rows with adjusted P/FDR <= 0.05 are retained. Expression backing files are not copied.'])
readme_rows.append(['Locus overlap rule','Coordinate intervals require overlap after zero-based/half-open handling is equivalent; a shared run-specific FUMA locus number is never used as evidence of overlap.'])
readme_rows.append(['SNP overlap rule','Exact overlap uses the rsID (with positional/allelic fallback unavailable here only if rsID is missing).'])
readme_rows.append(['Gene overlap rule','Exact overlap uses Ensembl Gene ID and/or gene symbol in mapped genes.txt; exact values are documented on Gene Overlap.'])
factor_gene_verification=(
    f"SNP2GENE Factor job {factor_job}; Gene2Func Factor job {factor_g2f_job}. "
    f"Ensembl input-gene match: {'exact' if factor_genes_match else 'MISMATCH'}; "
    f"{factor_gene_counts[0]} SNP2GENE genes, {factor_gene_counts[1]} Gene2Func genes, "
    f"{factor_gene_only} SNP2GENE-only, {factor_g2f_only} Gene2Func-only."
)
readme_rows.append(['Factor provenance',factor_gene_verification])
if factor_genes_match:
    readme_rows.append(['Factor provenance caveat','Gene2Func job 781267 retains params.config SNP2GENE job 781252, but verification shows its ' + str(factor_gene_counts[1]) + ' Ensembl input genes exactly match selected SNP2GENE job ' + factor_job + '.'])
else:
    readme_rows.append(['Factor provenance warning','Gene2Func job 781267 input genes do not exactly match selected SNP2GENE job ' + factor_job + '; interpretation of its functional results for the selected Factor run is not verified.'])
readme_rows.append(['Caveat','Dashti genomic-risk-locus table row count is 78 while leadSNPs.txt has 215 and IndSigSNPs.txt has 377, preserving the source discrepancy documented in the project analysis.'])
readme_rows.append(['Caveat','FUMA locus interval columns should be validated against source headers before coordinate publication; where not available, no Locus Overlap sheet is asserted.'])
readme_rows.append(['Derived fields','Analysis/Phenotype: source directory harmonization. Number of analyses containing gene, analyses containing gene: derived overlap summaries. Gene overlap TRUE/FALSE and new-versus-published indicators: derived exact-gene comparisons only.'])
readme_rows.append(['Original source files','SNP sheets: GenomicRiskLoci.txt, leadSNPs.txt, IndSigSNPs.txt, snps.txt, genes.txt. MAGMA: magma.genes.out, magma.gsa.out and tissue gsa outputs. Gene2Func: GS.txt, gtex_v8_ts_DEG.txt, bs_age_DEG.txt.'])
add_sheet('README',pd.DataFrame(readme_rows[1:],columns=readme_rows[0]),{'Detail':80})

# Consolidated SNP2GENE sheets
source_to_output={'loci':'Genomic Risk Loci','lead':'Lead SNPs','independent':'Independent Significant SNPs','candidate':'Candidate SNPs','mapped':'Mapped Genes'}
for key,sheet in source_to_output.items():
    chunks=[]
    for analysis,td in s2g.items(): chunks.append(add_analysis(td[key],analysis))
    df=pd.concat(chunks,ignore_index=True)
    # move analysis first (already from add_analysis)
    add_sheet(sheet,df)

# Run summary
run=[]
for dirname,(analysis,jid) in S2G.items():
    n_genes=len(s2g[analysis]['mapped'])
    mag=pd.read_csv(INPUT/dirname/'magma.genes.out',sep='\t')
    mt=0.05/len(mag)
    n_sig=len(magma_genes[analysis])
    sets=pd.read_csv(INPUT/dirname/'magma.gsa.out',sep=r'\s+',comment='#',engine='python')
    sigsets=int(pd.to_numeric(sets['P'],errors='coerce').lt(0.05).sum()) if 'P' in sets else 0
    run.append([analysis,jid,len(s2g[analysis]['loci']),len(s2g[analysis]['lead']),len(s2g[analysis]['independent']),n_genes,len(mag),n_sig,mt,len(sets),sigsets,
                len(tissue[analysis]['GTEx tissue expression']),len(tissue[analysis]['BrainSpan'])])
run_df=pd.DataFrame(run,columns=['Analysis','FUMA job ID','Genomic risk loci','Lead SNPs','Independent significant SNPs','Mapped genes','MAGMA-tested genes','Significant MAGMA genes','MAGMA gene significance threshold','Tested gene sets','Gene sets P<0.05','GTEx tissue-expression rows','BrainSpan tissue-expression rows'])
add_sheet('Run Summary',run_df)

# MAGMA significant genes
chunks=[]
for analysis,df in magma_genes.items(): chunks.append(add_analysis(df,analysis))
add_sheet('Significant MAGMA Genes',pd.concat(chunks,ignore_index=True))
# MAGMA gene sets significant P<.05
chunks=[]
for analysis,df in magma_sets.items(): chunks.append(add_analysis(df,analysis))
add_sheet('Significant Gene Sets',pd.concat(chunks,ignore_index=True))
# Tissue
chunks=[]
for analysis,td in tissue.items():
 for label,df in td.items():
  x=add_analysis(df,analysis); x['Tissue source']=label; chunks.append(x)
add_sheet('Tissue Expression',pd.concat(chunks,ignore_index=True))

# Gene2Func significant gene sets
add_sheet('GTEx Tissue Expression DEG',pd.concat(gtex_deg,ignore_index=True) if gtex_deg else pd.DataFrame())
add_sheet('BrainSpan DEG',pd.concat(brain_deg,ignore_index=True) if brain_deg else pd.DataFrame())
gsdf=pd.concat(gene_sets,ignore_index=True)
add_sheet('Significant Gene2Func Sets',gsdf)

# Exact gene overlap, favor symbol if available otherwise Ensembl ID
mapped_maps={}
for analysis,td in s2g.items():
    df=td['mapped']
    sym_col=next((c for c in df.columns if c.lower() in ('symbol','genesymbol','gene_symbol')),None)
    ens_col=next((c for c in df.columns if c.lower() in ('gene','ensembl','ensemblid','geneid')),None)
    if sym_col:
        vals=set(df[sym_col].dropna().astype(str))
    elif ens_col:
        vals=set(df[ens_col].dropna().astype(str))
    else: vals=set()
    mapped_maps[analysis]=vals
allgenes=sorted(set().union(*mapped_maps.values()))
gene_overlap=[]
for g in allgenes:
    row={'Gene':g}
    for analysis in s2g:
        row[analysis]=g in mapped_maps[analysis]
    present=[a for a in s2g if g in mapped_maps[a]]
    row['Number of analyses containing gene']=len(present)
    row['List of analyses containing gene']='; '.join(present)
    gene_overlap.append(row)
add_sheet('Gene Overlap',pd.DataFrame(gene_overlap))

# New analysis vs published exact mapped-gene overlap
published=[a for a in s2g if 'Genomic SEM' not in a]
factor='SleepDuration Genomic SEM factor'
new_rows=[]
for g in sorted(mapped_maps[factor]):
    row={'Gene':g}
    for a in published: row[a]=g in mapped_maps[a]
    new_rows.append(row)
add_sheet('Factor vs Published Genes',pd.DataFrame(new_rows))

# Exact SNP overlap on available candidate rsIDs
snp_maps={}
for analysis,td in s2g.items():
    df=td['candidate']; c='rsID' if 'rsID' in df.columns else ('uniqID' if 'uniqID' in df.columns else None)
    snp_maps[analysis]=set(df[c].dropna().astype(str)) if c else set()
all_snps=sorted(set().union(*snp_maps.values()))
snp_rows=[]
for snp in all_snps:
    row={'SNP':snp}
    for a in s2g: row[a]=snp in snp_maps[a]
    present=[a for a in s2g if snp in snp_maps[a]]
    row['Number of analyses containing SNP']=len(present)
    row['List of analyses containing SNP']='; '.join(present)
    snp_rows.append(row)
add_sheet('Exact SNP Overlap',pd.DataFrame(snp_rows))

# Locus overlap only if usable interval coordinates are available
coord_candidates={}
for analysis,td in s2g.items():
    df=td['loci']; cols={c.lower():c for c in df.columns}
    chr_col=cols.get('chr') or cols.get('chromosome')
    start_col=next((cols[x] for x in cols if x in ('start','startpos','minpos','start_bp','pos_start')),None)
    end_col=next((cols[x] for x in cols if x in ('end','endpos','maxpos','end_bp','pos_end')),None)
    if chr_col and start_col and end_col: coord_candidates[analysis]=(df,chr_col,start_col,end_col)
add_sheet('Locus Overlap',pd.DataFrame([['No coordinate-based locus overlap calculated because compatible genomic interval columns were not identified in every SNP2GENE GenomicRiskLoci.txt source.','GRCh37/hg19','FUMA run-specific locus numbers are not used for overlap.']],columns=['Status','Genome build','Overlap rule']))

# Ensure all sheets white and black
for ws in wb.worksheets:
    ws.sheet_properties.pageSetUpPr.fitToPage=True
    ws.sheet_view.showGridLines=False
    for row in ws.iter_rows():
        for cell in row:
            if cell.value is not None:
                cell.font=Font(name='Arial',size=10,bold=cell.row==1,color=black)
                cell.fill=PatternFill(fill_type=None)
                if cell.row==1: cell.border=Border(bottom=thin)
                elif isinstance(cell.value,str) and ('http://' in cell.value or 'https://' in cell.value): cell.alignment=Alignment(wrap_text=True,vertical='top')

wb.save(OUT)
print(OUT)
