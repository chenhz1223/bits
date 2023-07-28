from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import StratifiedShuffleSplit, GroupShuffleSplit, train_test_split
import pandas as pd
import numpy as np
import warnings
warnings.filterwarnings("ignore", message=".*The 'nopython' keyword.*")
import shap

np.bool = np.bool_

def dat_split(x, y, group, method = None, testSize = 0.2, random_state = 42):
    if method == "None":   
        train_x, test_x, train_y, test_y = train_test_split(x, y, test_size = testSize, random_state = random_state)
        train_group, test_group = None, None
    elif method == "within":
        CV = StratifiedShuffleSplit(random_state=random_state, test_size=testSize)
        train_idx,test_idx=next(CV.split(x, group))
        train_x, test_x, train_y, test_y = x.iloc[train_idx], x.iloc[test_idx], y.iloc[train_idx], y.iloc[test_idx]
        train_group, test_group = group.iloc[train_idx], group.iloc[test_idx]
    elif method == "outside":
        CV = GroupShuffleSplit(random_state=random_state, test_size=testSize)
        train_idx,test_idx=next(CV.split(x, y, groups=group))
        train_x, test_x, train_y, test_y = x.iloc[train_idx], x.iloc[test_idx], y.iloc[train_idx], y.iloc[test_idx]
        train_group, test_group = group.iloc[train_idx], group.iloc[test_idx]
    return train_x, test_x, train_y, test_y, train_group, test_group
    
class RfInteraction:
    def __init__(self, method = None, random_state = 42, testSize = 0.2) -> None:
        self.method = method
        self.random_state = random_state
        self.testSize = testSize
        self.model = None
        #self.explainer = shap.TreeExplainer(self.model, feature_perturbation="tree_path_dependent")

    def fit(self, train_x, train_y, group = None,
        n_estimators = 100, max_depth = 5, min_samples_leaf = 5, 
        min_samples_split = 5, max_features = 0.5, random_state = 42):
        
        self.train_x = train_x
        self.train_y = train_y
        self.group = group
        # if y is binary, use random forest classifier, else use random forest regressor
        if len(np.unique(self.train_y)) == 2:
            self.model = RandomForestClassifier(n_estimators = n_estimators, max_depth = max_depth, 
                                                min_samples_leaf = min_samples_leaf, 
                                                min_samples_split = min_samples_split, max_features = max_features, random_state = random_state)
        else:
            self.model = RandomForestRegressor(n_estimators = n_estimators, max_depth = max_depth, 
                                               min_samples_leaf = min_samples_leaf, min_samples_split = min_samples_split, 
                                               max_features = max_features, random_state = random_state)
        self.model.fit(self.train_x, self.train_y)
    
    # get the prediction accuracy
    def get_accuracy(self, test_x, test_y):
        return self.model.score(test_x, test_y)
    
    # get interaction matrix
    def get_interaction(self):
        x = self.train_x
        explainer = shap.TreeExplainer(self.model, feature_perturbation="tree_path_dependent")
        shap_vals = np.abs(explainer.shap_interaction_values(x))
        self.shap_vals = shap_vals
        interaction_matrix = pd.DataFrame(shap_vals.mean(0),columns=list(x), index = list(x))
        for i in np.arange(interaction_matrix.shape[0]):
            interaction_matrix.iloc[i,i]=0
        return interaction_matrix


# test script
if __name__ == "__main__":

    # read 1.csv from the same folder, remove the first column
    df = pd.read_csv("Python/1.csv").iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "within")
    rf = RfInteraction(method = "within")
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    
    #print(rf.get_accuracy(test_x, test_y))
    print(rf.get_interaction())
    print(rf.shap_vals.shape)

        




            