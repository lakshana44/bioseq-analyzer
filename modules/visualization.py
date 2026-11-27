"""Interactive Plotly figures for BioSeq Analyzer."""
import plotly.graph_objects as go


def _layout(fig, title, x, y):
    fig.update_layout(title=title, xaxis_title=x, yaxis_title=y,
                      template='plotly_white', margin=dict(l=45,r=25,t=55,b=45))
    return fig


def composition_chart(counts, title='Sequence composition'):
    """Plot residue counts, with percentages in hover labels."""
    total = sum(counts.values())
    labels = list(counts)
    values = list(counts.values())
    percentages = [100*v/total if total else 0 for v in values]
    fig = go.Figure(go.Bar(x=labels, y=values, customdata=percentages,
                           marker_color='#0d9488',
                           hovertemplate='%{x}: %{y} (%{customdata:.2f}%)<extra></extra>'))
    return _layout(fig, title, 'Residue', 'Count')


def nucleotide_chart(stats):
    counts = dict(stats['counts'])
    if stats.get('ambiguous_count', 0):
        counts['Ambiguous'] = stats['ambiguous_count']
    return composition_chart(counts, 'Nucleotide composition')


def amino_acid_chart(stats):
    return composition_chart(stats['amino_acid_counts'], 'Amino acid composition')


def gc_content_chart(windows):
    fig = go.Figure(go.Scatter(x=[(w['start']+w['end'])/2 for w in windows],
        y=[w['gc_percent'] for w in windows], mode='lines+markers',
        customdata=[[w['start'],w['end']] for w in windows],
        line=dict(color='#0d9488'),
        hovertemplate='Window %{customdata[0]}–%{customdata[1]}: %{y:.2f}%<extra></extra>'))
    fig.update_yaxes(range=[0,100])
    return _layout(fig, 'Sliding-window GC content', 'Window midpoint (bp)', 'GC (%)')


def orf_chart(orfs, sequence_length):
    """Display inclusive ORF coordinates by reading frame."""
    fig = go.Figure()
    for strand, color in [('+','#0d9488'),('-','#6366f1')]:
        rows = [r for r in orfs if r['strand']==strand]
        if rows:
            fig.add_trace(go.Bar(y=[r['frame'] for r in rows],
                x=[r['end']-r['start']+1 for r in rows],
                base=[r['start']-0.5 for r in rows], orientation='h',
                name=f'{strand} strand', marker_color=color,
                customdata=[[r['start'],r['end'],r['length_aa']] for r in rows],
                hovertemplate='Frame %{y}<br>%{customdata[0]}–%{customdata[1]} bp<br>%{customdata[2]} aa<extra></extra>'))
    fig.update_layout(barmode='overlay')
    fig.update_xaxes(range=[0.5,sequence_length+0.5])
    fig.update_yaxes(categoryorder='array',categoryarray=['-3','-2','-1','+3','+2','+1'])
    if not orfs:
        fig.add_annotation(text='No complete ORFs found', xref='paper',yref='paper',x=.5,y=.5,showarrow=False)
    return _layout(fig,'Open reading frames','Sequence position (bp)','Reading frame')


def comparison_chart(records, metric='length'):
    """Compare a numeric metric across records with id and metric keys."""
    rows = [r for r in records if r.get(metric) is not None]
    fig = go.Figure(go.Bar(x=[str(r['id']) for r in rows],
                           y=[r[metric] for r in rows], marker_color='#0d9488'))
    return _layout(fig, 'Sequence comparison', 'Sequence ID', metric.replace('_',' ').capitalize())
