import toytree
import plotly.graph_objs as go
from plotly.subplots import make_subplots

def getStatistics():
    pass

def renderNJTTree(tree,layout='unrooted',color_samples=None):
    tree_string = str(tree)
    viz_tree = toytree.tree(tree_string)
    print (viz_tree.get_tip_labels())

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
    toytree.save(canvas, "test_njtree.html")

def createManhattanPlot():
    pass

def getPCAFigs(scatter_plot,bar_chart):
    fig = make_subplots(rows=1, cols=2, subplot_titles=('PCA','PCA'))
    pass

def createStructureFig():
    pass

def getGEAFig():
    pass