import toytree

def getStatistics():
    pass

def renderNJTTree(tree):
    tree_string = str(tree)
    viz_tree = toytree.tree(tree_string)

    canvas, axes, mark = viz_tree.draw(layout="circular")
    toytree.save(canvas, "test_njtree.html")

def createManhattanPlot():
    pass

def getPCAFigs():
    pass

def createStructureFig():
    pass

def getGEAFig():
    pass