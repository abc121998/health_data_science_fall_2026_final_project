class Workflow():
    def __init__(self):
        self.workflow_name = None

class PopulationWorkflow(Workflow):
    def __init__(self):
        self.workflow_name = 'Population Structure'

class GEAWorkflow(Workflow):
    def __init__(self):
        self.workflow_name = 'GEA'
