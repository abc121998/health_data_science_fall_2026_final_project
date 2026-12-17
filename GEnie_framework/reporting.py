import toytree
import plotly.graph_objs as go
from plotly.subplots import make_subplots
import matplotlib.pyplot as plt
from qmplot import manhattanplot
from GEnie_framework.config import REPORT_FOLDER

report_folder = str(REPORT_FOLDER) + "/"

def getStatistics():
    pass

def renderNJTTree(tree,layout='unrooted',color_samples=None):
    """Render a Neighbor-Joining phylogenetic tree with toytree and save it as an HTML report.

       :param tree: Neighbor-Joining tree object.
       :type tree: skbio.TreeNode
       :param layout: Toytree layout style (e.g., ``'unrooted'`` or ``'c'``).
       :type layout: str
       :param color_samples: Optional dictionary mapping tip labels to hex/named colors.
       :type color_samples: dict or None
       """
    tree_string = str(tree)
    viz_tree = toytree.tree(tree_string)

    if layout in ['c']:
        edge_type = 'c'
    else:
        edge_type = 'p'
    if color_samples:
        tip_colors = [color_samples[name] for name in viz_tree.get_tip_labels()]
        canvas, axes, mark = viz_tree.draw(layout=layout,edge_type=edge_type ,tip_labels_align=False,
                                           tip_labels_colors = tip_colors)
    else:
        canvas, axes, mark = viz_tree.draw(layout=layout,edge_type=edge_type ,tip_labels_align=False)
    toytree.save(canvas, report_folder + "test_njtree.html")

def createManhattanPlot(pos_with_p_values):
    """Generate and save a Manhattan plot of genome-wide or single-chromosome association p-values.

        :param pos_with_p_values: DataFrame containing ``['#CHROM', 'POS', 'P']`` columns.
        :type pos_with_p_values: pd.DataFrame
        """
    print(pos_with_p_values)
    # generate manhattan plot and set an output file.
    if pos_with_p_values['#CHROM'].nunique() == 1:
        chrom = pos_with_p_values['#CHROM'].unique()[0]
        start_pos = pos_with_p_values['#POS'].min()
        end_pos = pos_with_p_values['#POS'].max()
        ax = manhattanplot(pos_with_p_values, CHR=chrom)
        ax.set_xlim([start_pos, end_pos])
    else:
        ax = manhattanplot(pos_with_p_values)


    ax.figure.savefig(report_folder + "output_manhattan_plot.png")
    plt.show()


def getPCAFigs(scatter_plot,bar_chart):
    """Display and export interactive HTML files for the PCA variance scree bar chart and scatter plot.

    :param scatter_plot: 2D PCA scatter figure.
    :type scatter_plot: plotly.graph_objects.Figure
    :param bar_chart: Explained variance ratio bar chart.
    :type bar_chart: plotly.graph_objects.Figure
    """
    fig = make_subplots(rows=1, cols=2, subplot_titles=('PCA','PCA'))
    bar_chart.show()
    bar_chart.write_html(report_folder + 'pca_bar.html')
    scatter_plot.show()
    scatter_plot.write_html(report_folder + 'pca_scatter.html')

    pass

def createStructureFig():
    pass

def getGEAFig():
    pass