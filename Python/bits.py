from utils import *

class bits():
    def __init__(self, method = None, random_state = 42, testSize = 0.2) -> None:
        self.method = method
        self.random_state = random_state
        self.testSize = testSize
        self.model = None
        self.is_classifier=False
    