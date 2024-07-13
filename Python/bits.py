from utils import *
from bits_rf import *
from bits_gpb import *
from bits_bart_pymc import *

class bits():
    def __init__(self, random_state = 42) -> None:
        self.random_state = random_state
        self.model = None
        self.is_classifier=False

    def fit_rf(self, train_x, train_y, n_estimators = 100, max_depth = 5, min_samples_leaf = 5):
        self.model = RfInteraction(random_state = self.random_state)
        self.model.fit(train_x, train_y, n_estimators = n_estimators, max_depth = max_depth, min_samples_leaf = min_samples_leaf)

    def fit_gpb(self, train_x, train_y, train_groups, train_coords=None):
        self.model = GPBoostInteraction(random_state = self.random_state)
        self.model.fit(train_x, train_y, train_groups, train_coords)

    def fit_bart(self, X, y, batch, separate_trees=False, tune=1000, draws=500, random_seed=11):
        self.model = BARTInteraction(X, y, batch)
        self.model.fit(separate_trees=separate_trees, tune=tune, draws=draws, random_seed=random_seed)

    def evaluate(self, test_x, test_y):
        return self.model.evaluate(test_x, test_y)
    
    def predict(self, test_x, test_groups, coords_test=None):
        # if the model is random forest, use predict method, otherwise use predict_proba method
        if isinstance(self.model, RfInteraction):
            return self.model.predict(test_x)
        else:
            return self.model.predict_proba(test_x, test_groups, coords_test)
    
    def get_interaction(self):
        return self.model.get_interaction()


    
    