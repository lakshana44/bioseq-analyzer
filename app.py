"""BioSeq Analyzer — interactive biological sequence analysis."""
import pandas as pd
import streamlit as st
from modules.sequence_utils import parse_input, validate_sequence
from modules.dna_rna_analysis import (nucleotide_statistics, reverse_complement, transcribe,
    translate, six_frame_translation, sliding_gc, motif_search, find_orfs)
from modules.protein_analysis import analyze_protein
from modules.database_api import fetch_sequence, DatabaseError
from modules.visualization import (nucleotide_chart, amino_acid_chart, gc_content_chart,
    orf_chart, comparison_chart)

st.set_page_config(page_title='BioSeq Analyzer', layout='wide')
st.markdown("""
<style>
.block-container {max-width:1280px; padding:5rem 2.5rem 3rem !important;}
.hero {border-bottom:2px solid #722F37; padding:0 0 20px; margin-bottom:24px; overflow:visible;}
.hero h1 {font-family:Georgia,serif; color:#243D35; font-size:40px !important; line-height:1.3 !important; font-weight:600; margin:0 !important; padding:0 !important; overflow:visible;}
.hero p {color:#302D29; font-size:18px !important; line-height:1.5; margin:8px 0 0;}
h2,h3 {color:#243D35 !important; font-weight:600 !important; line-height:1.4 !important;}
h2 {font-size:28px !important;} h3 {font-size:23px !important;}
[data-testid="stSidebar"] {background:#C7BEAC; border-right:1px solid #A99F8C;}
[data-testid="stSidebar"] h3 {font-size:22px !important;}
[data-testid="stMarkdownContainer"] p, [data-testid="stWidgetLabel"] p, [data-testid="stRadio"] label p {font-size:17px !important; line-height:1.5 !important;}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p, [data-testid="stCaptionContainer"] span {font-size:15px !important; color:#50483D !important; opacity:1 !important; line-height:1.6 !important;}
[data-testid="stMetric"] {border-bottom:1px solid #BDB3A2; padding:12px 14px 16px; min-height:100px;}
[data-testid="stMetricValue"] {font-size:32px !important; color:#243D35; font-variant-numeric:tabular-nums;}
[data-testid="stMetricLabel"] p {font-size:17px !important;}
.stTabs [data-baseweb="tab-list"] {gap:10px; flex-wrap:wrap;}
.stTabs [data-baseweb="tab"] {padding:10px 14px; font-weight:600;}
.stTabs [data-baseweb="tab"] p {font-size:17px !important;}
.stButton button,.stDownloadButton button {border-radius:5px; min-height:44px; padding:8px 18px;}
.stButton button,.stDownloadButton button,[data-testid="stFileUploader"] button {background:#722F37 !important; color:#FAF7EF !important; border:1px solid #722F37 !important;}
.stButton button p,.stDownloadButton button p,[data-testid="stFileUploader"] button p {font-size:17px !important; color:#FAF7EF !important;}
.stButton button:hover,.stDownloadButton button:hover,[data-testid="stFileUploader"] button:hover {background:#59232B !important; border-color:#59232B !important;}
.stButton button:focus-visible,.stDownloadButton button:focus-visible {outline:2px solid #243D35; outline-offset:3px;}
.stTextArea textarea,.stTextInput input,.stNumberInput input {font-size:17px !important; background:#FAF7EF !important; color:#302D29 !important;}
.stTextArea textarea::placeholder,.stTextInput input::placeholder {color:#70675B !important; opacity:1;}
[data-baseweb="textarea"],[data-baseweb="input"],[data-baseweb="select"] > div {background:#FAF7EF !important;}
[data-baseweb="select"] {font-size:17px !important;}
[data-testid="stAlert"] [data-baseweb="notification"] {background:#F5EEE2 !important; color:#243D35 !important; border:1px solid #BDB3A2;}
.bio-notice {background:#F5EEE2; border-left:3px solid #722F37; padding:14px 18px; color:#243D35; font-size:17px; line-height:1.5; margin:8px 0 16px;}
.bio-table {overflow-x:auto; margin:10px 0 18px; border:1px solid #BDB3A2;}
.bio-table table {width:100%; border-collapse:collapse; font-size:17px; color:#302D29; background:#F5F0E6;}
.bio-table th,.bio-table td {padding:13px 24px !important; text-align:center !important; border-bottom:1px solid #D4CCBD; vertical-align:middle;}
.bio-table th {background:#DCD6C8; color:#243D35; font-weight:600;}
.bio-table .num {text-align:center !important; font-variant-numeric:tabular-nums;}
.bio-table tr:last-child td {border-bottom:0;}
@media(max-width:700px) {.block-container {padding:4.5rem 1rem 2rem !important;} .hero h1 {font-size:32px !important;} .bio-table th,.bio-table td {padding:10px 12px !important;}}

/* Final typography and navigation overrides. */
html {font-size:18px !important;}
.hero h1 {font-size:44px !important;}
h2 {font-size:26px !important;} h3 {font-size:21px !important;}
[data-testid="stSidebar"] h3 {font-size:20px !important;}
[data-testid="stMetricValue"] > div, [data-testid="stMetricValue"] span {font-size:32px !important; line-height:1.3 !important;}
[data-testid="stMetricLabel"] p {font-size:17px !important;}
[data-testid="stMarkdownContainer"] li, [data-testid="stCheckbox"] label p, [data-testid="stExpander"] summary p, [data-baseweb="select"] span, [data-baseweb="select"] input {font-size:17px !important;}
[data-testid="stCode"] pre, [data-testid="stCode"] code {font-size:16px !important;}
.stTabs [data-baseweb="tab-list"] {gap:8px; border-bottom:0 !important; padding:4px 0 12px;}
.stTabs [data-baseweb="tab"] {background:#FAF7EF !important; border:1px solid #BDB3A2 !important; border-radius:5px !important; color:#243D35 !important; min-height:48px; padding:10px 18px !important;}
.stTabs [data-baseweb="tab"] p {font-size:17px !important; font-weight:600 !important; color:inherit !important;}
.stTabs [data-baseweb="tab"][aria-selected="true"] {background:#722F37 !important; border-color:#722F37 !important; color:#FAF7EF !important;}
.stTabs [data-baseweb="tab"]:focus-visible {outline:2px solid #243D35; outline-offset:2px;}
.stTabs [data-baseweb="tab-highlight"], .stTabs [data-baseweb="tab-border"] {display:none !important;}
.bio-table table {font-size:16px !important;}
.bio-table th,.bio-table td {font-size:16px !important;}
@media(max-width:700px) {.hero h1 {font-size:34px !important;} .stTabs [data-baseweb="tab"] {padding:8px 12px !important;}}

/* Semantic selectors support Streamlit's current tab and metric markup. */
[data-testid="stTabs"] [role="tablist"] {gap:10px !important; flex-wrap:wrap; border:0 !important; padding:6px 0 14px;}
[data-testid="stTabs"] button[role="tab"] {background:#FAF7EF !important; color:#243D35 !important; border:1px solid #BDB3A2 !important; border-radius:5px !important; padding:12px 20px !important; min-height:48px; font-size:19px !important; font-weight:600 !important;}
[data-testid="stTabs"] button[role="tab"][aria-selected="true"] {background:#722F37 !important; border-color:#722F37 !important; color:#FAF7EF !important;}
[data-testid="stTabs"] button[role="tab"] * {color:inherit !important; font-size:19px !important; font-weight:600 !important;}
[data-testid="stTabs"] [data-baseweb="tab-highlight"], [data-testid="stTabs"] [data-baseweb="tab-border"] {display:none !important;}
[data-testid="stMetricValue"], [data-testid="stMetricValue"] * {font-size:34px !important; font-weight:600 !important; line-height:1.3 !important; color:#243D35 !important;}
[data-testid="stMetricLabel"] *, [data-testid="stWidgetLabel"] *, [data-testid="stRadio"] label *, [data-testid="stMarkdownContainer"] p {font-size:19px !important;}
[data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] * {font-size:17px !important; color:#50483D !important;}
[data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {font-size:19px !important;}
[data-testid="stButton"] button *, [data-testid="stDownloadButton"] button *, [data-testid="stFileUploader"] button * {font-size:18px !important;}
.bio-table th,.bio-table td {font-size:18px !important;}
.stTextArea textarea,.stTextInput input,.stNumberInput input {font-size:19px !important;}
[data-testid="stCode"] pre, [data-testid="stCode"] code {font-size:17px !important;}
/* Unified final sizing and alignment. */
.bio-table table, .bio-table th, .bio-table td {font-size:18px !important; text-align:center !important;}
.bio-table th, .bio-table td, .bio-table .num {padding:13px 24px !important; text-align:center !important; vertical-align:middle !important;}
[data-testid="stTabs"], .stTabs {margin-top:24px !important;}
[role="tablist"] {gap:12px !important; padding:4px 0 12px !important;}
[role="tab"] {background:#FAF7EF !important; color:#243D35 !important; border:1px solid #BDB3A2 !important; border-radius:5px !important; padding:10px 18px !important; font-size:18px !important;}
[role="tab"][aria-selected="true"] {background:#722F37 !important; color:#FAF7EF !important; border-color:#722F37 !important;}
[role="tab"] p, [role="tab"] span {font-size:18px !important; color:inherit !important;}
[data-testid="stMarkdownContainer"] p, [data-testid="stWidgetLabel"] p, [data-testid="stRadio"] label p, [data-testid="stCheckbox"] label p, [data-testid="stExpander"] summary p, [data-baseweb="select"] span, [data-baseweb="select"] input, .stTextArea textarea,.stTextInput input,.stNumberInput input,.bio-notice {font-size:18px !important;}
[data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p {font-size:18px !important;}
[data-testid="stCaptionContainer"] p {font-size:16px !important;}
@media(max-width:700px) {.bio-table th,.bio-table td,.bio-table .num {padding:10px 12px !important;}}
</style>
<div class="hero"><h1>BioSeq Analyzer</h1><p>Biological sequence analysis and visualization</p></div>
""", unsafe_allow_html=True)

def research_table(data, **kwargs):
    # Escape all user-supplied values before rendering HTML.
    from html import escape
    from pandas.api.types import is_numeric_dtype
    df = pd.DataFrame(data)
    numeric = [is_numeric_dtype(df[c]) for c in df.columns]
    def cell(value, is_num, tag):
        cls = ' class="num"' if is_num else ''
        if pd.isna(value): value = '—'
        elif isinstance(value, float): value = f'{value:.2f}'
        return f'<{tag}{cls}>{escape(str(value))}</{tag}>'
    header = ''.join(cell(c,n,'th') for c,n in zip(df.columns,numeric))
    rows = ''.join('<tr>'+''.join(cell(v,n,'td') for v,n in zip(row,numeric))+'</tr>' for row in df.itertuples(index=False,name=None))
    st.markdown('<div class="bio-table"><table><thead><tr>'+header+'</tr></thead><tbody>'+rows+'</tbody></table></div>', unsafe_allow_html=True)

def csv_download(rows, filename, key):
    st.download_button('Download CSV', pd.DataFrame(rows).to_csv(index=False), filename,
                       'text/csv', key=key)

def fasta_download(records, filename, key):
    content = ''.join(f'>{name}\n{seq}\n' for name, seq in records)
    st.download_button('Download FASTA', content, filename, 'text/plain', key=key)

def chart(fig, key):
    fig.update_layout(font=dict(family='Arial, sans-serif', size=18, color='#302D29'), paper_bgcolor='#EDE6D8', plot_bgcolor='#F5F0E6', colorway=['#243D35','#722F37','#81755F','#657B6D'], margin=dict(l=70,r=45,t=70,b=65), title_font=dict(size=21,color='#243D35'))
    fig.update_xaxes(automargin=True, gridcolor='#D4CCBD', tickfont=dict(color='#302D29', size=18), title_font=dict(color='#302D29', size=18))
    fig.update_yaxes(automargin=True, gridcolor='#D4CCBD', tickfont=dict(color='#302D29', size=18), title_font=dict(color='#302D29', size=18))
    palette = ['#243D35','#722F37','#81755F','#657B6D']
    for i, trace in enumerate(fig.data):
        if trace.type == 'bar':
            trace.marker.color = '#243D35'
        elif trace.type == 'scatter':
            trace.line.color = palette[i % len(palette)]
            trace.marker.color = palette[i % len(palette)]
    st.plotly_chart(fig, use_container_width=True, key=key, theme=None,
                    config={'displaylogo': False, 'toImageButtonOptions': {'format': 'png'}})

with st.sidebar:
    st.markdown('### Analysis workspace')
    st.caption('Choose an input source')
    source = st.radio('Input source', ['Manual / FASTA text', 'Upload FASTA', 'Public database'])
    kind = st.selectbox('Sequence type', ['Auto', 'DNA', 'RNA', 'Protein'])
    st.caption('Auto detection defaults to DNA for ambiguous nucleotide-like sequences. Override when necessary.')
    st.divider()
    st.markdown('**Supported workflows**')
    st.caption('DNA & RNA · Protein properties · ORFs · Motifs · NCBI · UniProt')
    st.divider()
    
st.subheader('Sequence input')
content = None
if source == 'Manual / FASTA text':
    def load_example():
        st.session_state['manual_sequence'] = '>example\nATGGCTGCTTAACCGGATGAAATAG'
    content = st.text_area('Enter sequence or FASTA records', height=150,
                           placeholder='>example\nATGGCTGCTTAA', key='manual_sequence')
    st.button('Load example', on_click=load_example)
elif source == 'Upload FASTA':
    upload = st.file_uploader('Upload FASTA', type=['fasta','fa','fna','faa','fas','txt'])
    if upload:
        content = upload.getvalue()
else:
    db = st.selectbox('Database', ['NCBI nucleotide','NCBI protein','UniProt'])
    accession = st.text_input('Accession ID', placeholder='e.g. P69905 for UniProt')
    if st.button('Retrieve sequence', type='primary'):
        try:
            with st.spinner('Retrieving FASTA…'):
                fasta = fetch_sequence('UniProt' if db == 'UniProt' else 'NCBI', accession,
                                       'protein' if db == 'NCBI protein' else 'nuccore')
            st.session_state['remote'] = (db, accession, fasta)
        except (ValueError, DatabaseError) as exc:
            st.error(str(exc))
    remote = st.session_state.get('remote')
    if remote and remote[:2] == (db, accession):
        content = remote[2]
        st.code(content[:2000], language=None)

if not content:
    st.markdown('<div class="bio-notice">Enter a sequence, upload a FASTA file or retrieve a public accession to begin.</div>', unsafe_allow_html=True)
    for col, heading, detail in zip(st.columns(3), ['Nucleotide analysis', 'Protein profiling', 'Database retrieval'], ['GC content, translation, ORFs and motif search.', 'Molecular weight, pI, stability and amino acid composition.', 'Retrieve public FASTA records from NCBI and UniProt.']):
        with col:
            st.markdown('**' + heading + '**')
            st.caption(detail)
    st.stop()
try:
    records = parse_input(content)
    if len(records) > 100 or sum(len(r.seq) for r in records) > 500000:
        raise ValueError('Interactive analysis supports up to 100 records and 500,000 total residues.')
except (ValueError, UnicodeError) as exc:
    st.error(str(exc)); st.stop()

resolved = []
summary = []
for i, record in enumerate(records):
    try:
        effective_kind = 'Protein' if kind == 'Auto' and source == 'Public database' and db in ('UniProt', 'NCBI protein') else kind
        seq, typ = validate_sequence(str(record.seq), effective_kind)
        label = f'{i+1}: {record.id}'
        row = {'id': label, 'type': typ, 'length': len(seq)}
        if typ in ('DNA','RNA'):
            row['gc_percent'] = nucleotide_statistics(seq, typ)['gc_percent']
        resolved.append((label, seq, typ))
        summary.append(row)
    except ValueError as exc:
        st.warning(f'{record.id}: {exc}')
if not resolved:
    st.stop()

st.divider()
st.subheader('Sequence overview')
research_table(pd.DataFrame(summary), use_container_width=True, hide_index=True)
csv_download(summary, 'sequence_summary.csv', 'summary_csv')
if len(summary) > 1:
    chart(comparison_chart(summary), 'comparison')
    if any('gc_percent' in r for r in summary):
        chart(comparison_chart(summary, 'gc_percent'), 'gc_comparison')
st.divider()
st.subheader('Detailed analysis')
selected = st.selectbox('Select record for detailed analysis', range(len(resolved)),
                        format_func=lambda i: resolved[i][0])
label, seq, typ = resolved[selected]
a,b,c = st.columns(3)
a.metric('Sequence type', typ); b.metric('Length', f'{len(seq):,}'); c.metric('Valid records', len(resolved))
with st.expander('Sequence preview'):
    st.code(seq[:5000], language=None)
fasta_download([(label.replace(' ', '_'), seq)], 'selected.fasta', 'selected_fasta')

if typ in ('DNA','RNA'):
    stats = nucleotide_statistics(seq, typ)
    st.markdown('<div style="height:12px" aria-hidden="true"></div>', unsafe_allow_html=True)
    overview, transform, coding, motif = st.tabs(['Composition','Transformations','Coding regions','Motif search'])
    with overview:
        a,b,c = st.columns(3)
        a.metric('GC content', f"{stats['gc_percent']:.2f}%")
        b.metric('AT / AU content', f"{stats['at_percent']:.2f}%")
        c.metric('Ambiguous residues', stats['ambiguous_count'])
        chart(nucleotide_chart(stats), 'nucleotide')
        window = st.number_input('GC window size', 1, len(seq), min(50,len(seq)))
        step = st.number_input('Window step', 1, len(seq), min(10,len(seq)))
        if (len(seq)-window)//step > 20000:
            st.warning('Increase the step to limit the plot to 20,001 windows.')
        else:
            windows = sliding_gc(seq, window, step)
            chart(gc_content_chart(windows), 'gc_window')
            csv_download(windows, 'gc_windows.csv', 'gc_csv')
    with transform:
        outputs = {'reverse_complement': reverse_complement(seq, typ), 'translation': translate(seq)}
        if typ == 'DNA': outputs['transcription'] = transcribe(seq)
        for name, value in outputs.items():
            st.markdown('**'+name.replace('_',' ').title()+'**')
            st.code(value[:5000] or '(No complete codon)', language=None)
        fasta_download([(k,v) for k,v in outputs.items() if v], 'transformations.fasta', 'transforms')
    with coding:
        st.caption('Standard genetic code; complete start-to-stop ORFs on both strands. Coordinates are 1-based and include stop codons.')
        minimum = st.number_input('Minimum ORF length (amino acids)', 1, 100000, 10)
        if st.checkbox('Run ORF analysis'):
            if len(seq) > 50000:
                st.warning('ORF analysis is limited to 50,000 residues in this interactive version.')
            else:
                orfs = find_orfs(seq, minimum)
                st.write(f'{len(orfs)} complete ORFs found')
                chart(orf_chart(orfs, len(seq)), 'orf')
                if orfs:
                    research_table(pd.DataFrame(orfs).drop(columns=['sequence','protein']), hide_index=True)
                    csv_download(orfs, 'orfs.csv', 'orf_csv')
                    fasta_download([(f'ORF_{i+1}',r['protein']) for i,r in enumerate(orfs)], 'orf_proteins.fasta', 'orf_fasta')
        with st.expander('Six-frame translation'):
            frames = six_frame_translation(seq)
            for frame, protein in frames.items():
                st.write(f'Frame {frame}'); st.code(protein[:1000], language=None)
            fasta_download([(f'frame_{k}',v) for k,v in frames.items() if v], 'six_frames.fasta', 'frames')
    with motif:
        pattern = st.text_input('Exact nucleotide motif', placeholder='ATG')
        if pattern:
            try:
                hits = motif_search(seq, pattern)
                st.write(f'{len(hits)} overlapping or non-overlapping matches')
                if hits:
                    research_table(pd.DataFrame(hits), hide_index=True)
                    csv_download(hits, 'motif_hits.csv', 'motif_csv')
            except ValueError as exc: st.error(str(exc))
else:
    try:
        stats = analyze_protein(seq)
        st.subheader('Physicochemical properties')
        cols = st.columns(3)
        cols[0].metric('Molecular weight', f"{stats['molecular_weight']:,.2f} Da")
        cols[1].metric('Isoelectric point', f"{stats['isoelectric_point']:.2f}")
        cols[2].metric('GRAVY', f"{stats['gravy']:.3f}")
        cols = st.columns(3)
        cols[0].metric('Instability index', f"{stats['instability_index']:.2f}")
        cols[1].metric('Predicted stability', stats['stability'])
        cols[2].metric('Aromaticity', f"{stats['aromaticity']:.3f}")
        chart(amino_acid_chart(stats), 'amino_acids')
        st.caption('Secondary structure fractions are composition-based estimates, not structural predictions.')
        st.json(stats['secondary_structure_fractions'])
        csv_download([{k:v for k,v in stats.items() if not isinstance(v,dict)}], 'protein_properties.csv', 'protein_csv')
        csv_download([{'residue':k,'count':v,'percent':stats['amino_acid_percentages'][k]} for k,v in stats['amino_acid_counts'].items()], 'amino_acids.csv', 'aa_csv')
    except ValueError as exc:
        st.error(str(exc))
st.divider()
st.caption('BioSeq Analyzer | Educational and research use; not a clinical diagnostic tool.')
