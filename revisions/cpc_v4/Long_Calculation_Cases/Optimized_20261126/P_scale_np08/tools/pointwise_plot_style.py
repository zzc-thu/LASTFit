"""Shared style measured at the final 160-mm manuscript text width."""
import matplotlib as mpl

TEXT_WIDTH_IN=160/25.4
REFERENCE_POINTS=TEXT_WIDTH_IN*72/2050
TARGET=dict(axis_pt=50*REFERENCE_POINTS,tick_pt=38*REFERENCE_POINTS,
            legend_pt=38*REFERENCE_POINTS,title_pt=46*REFERENCE_POINTS,
            line_pt=.9,axes_pt=.65,grid_pt=.35,marker_pt=3.2)
COLORS=dict(primary='#185ac8',secondary='#ce3b30',residual='#555555')
def apply(fig,paper_fraction):
    ratio=TEXT_WIDTH_IN*paper_fraction/fig.get_size_inches()[0]
    for ax in fig.axes:
        ax.xaxis.label.set_fontsize(TARGET['axis_pt']/ratio)
        ax.yaxis.label.set_fontsize(TARGET['axis_pt']/ratio)
        ax.title.set_fontsize(TARGET['title_pt']/ratio)
        for axis in [ax.xaxis,ax.yaxis]:
            axis.get_offset_text().set_fontsize(TARGET['tick_pt']/ratio)
        ax.tick_params(labelsize=TARGET['tick_pt']/ratio,width=TARGET['axes_pt']/ratio,
                       length=2.5/ratio,direction='in',top=True,right=True)
        for spine in ax.spines.values():spine.set_linewidth(TARGET['axes_pt']/ratio)
        for grid in ax.get_xgridlines()+ax.get_ygridlines():
            grid.set_color('#e5e5e5');grid.set_linewidth(TARGET['grid_pt']/ratio)
        for line in ax.lines:
            line.set_linewidth(TARGET['line_pt']/ratio)
            if line.get_marker() not in [None,'','None','none',' ']:
                line.set_markersize((2.0 if line.get_marker()=='.' else TARGET['marker_pt'])/ratio)
                line.set_markeredgewidth(.65/ratio)
        legend=ax.get_legend()
        if legend is not None:style_legend(legend,ratio)
        for txt in ax.texts:
            if txt.get_text().startswith('('):txt.set_fontsize(TARGET['title_pt']/ratio)
    for legend in fig.legends:style_legend(legend,ratio)
    return dict(paper_fraction=paper_fraction,canvas_width_in=float(fig.get_size_inches()[0]),
                print_scale=float(ratio),final_points=TARGET)
def style_legend(legend,ratio):
    legend.set_frame_on(False)
    for t in legend.get_texts():t.set_fontsize(TARGET['legend_pt']/ratio)
    for line in legend.get_lines():
        line.set_linewidth(TARGET['line_pt']/ratio)
        line.set_markersize(TARGET['marker_pt']/ratio)
