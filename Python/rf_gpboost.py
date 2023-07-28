from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.model_selection import StratifiedShuffleSplit, GroupShuffleSplit, train_test_split
import pandas as pd
import numpy as np
import gpboost as gpb
import shap, copy

def dataSplit(df, test_size=0.2):
    X = df[[f"V{i}" for i in range(1,5)]]
    Y = df['Y']
    group = df['batch.assignment']
    CV = StratifiedShuffleSplit(random_state=42, test_size=test_size)
    
    train_idx,test_idx=next(CV.split(X, group))

    df['w_in_batch']="train"
    df.loc[test_idx,"w_in_batch"]="test"

    CV = GroupShuffleSplit(random_state=42, test_size=test_size)

    train_idx,test_idx=next(CV.split(X,Y,groups=group))
    df['outside_batch']="train"
    df.loc[test_idx,"outside_batch"]="test"
    return df
    
class bits_rf:
    def __init__(self, x, y, group = None) -> None:
        self.x = x
        self.y = y
        self.group = group
        self.explainer = shap.TreeExplainer(self.model, feature_perturbation="tree_path_dependent")
        self.dat_split()
        self.model = self.fit()

    def fit(self, n_estimators = 100, max_depth = 5, min_samples_leaf = 5, min_samples_split = 5, max_features = 0.5, random_state = 42):
        # if y is binary, use random forest classifier, else use random forest regressor
        if len(np.unique(self.y)) == 2:
            self.model = RandomForestClassifier(n_estimators = n_estimators, max_depth = max_depth, 
                                                min_samples_leaf = min_samples_leaf, 
                                                min_samples_split = min_samples_split, max_features = max_features, random_state = random_state)
        else:
            self.model = RandomForestRegressor(n_estimators = n_estimators, max_depth = max_depth, 
                                               min_samples_leaf = min_samples_leaf, min_samples_split = min_samples_split, 
                                               max_features = max_features, random_state = random_state)
        self.model.fit(self.train_x, self.train_y)
        return self.model
    
    def dat_split(self, method = None, testSize = 0.2, random_state = 42):
        if method == "None":   
            self.train_x, self.test_x, self.train_y, self.test_y = train_test_split(self.x, self.y, test_size = testSize, random_state = random_state)
        elif method == "within":
            CV = StratifiedShuffleSplit(random_state=random_state, test_size=testSize)
            train_idx,test_idx=next(CV.split(self.x, self.group))
            self.train_x, self.test_x, self.train_y, self.test_y = self.x.iloc[train_idx], self.x.iloc[test_idx], self.y.iloc[train_idx], self.y.iloc[test_idx]
        elif method == "outside":
            CV = GroupShuffleSplit(random_state=random_state, test_size=testSize)
            train_idx,test_idx=next(CV.split(self.x, self.y, groups=self.group))
            self.train_x, self.test_x, self.train_y, self.test_y = self.x.iloc[train_idx], self.x.iloc[test_idx], self.y.iloc[train_idx], self.y.iloc[test_idx]
    
    # get the prediction accuracy
    def get_accuracy(self, method = None, testSize = 0.2, random_state = 42):
        self.dat_split(method = method, testSize = testSize, random_state=random_state)
        self.model = self.fit()
        return self.model.score(self.test_x, self.test_y)
    
    # get interaction matrix
    def get_interaction(self, method = None, testSize = 0.2, random_state = 42):
        x = self.train_x
        self.dat_split(method = method, testSize = testSize, random_state=random_state)
        self.model = self.fit()
        shap_vals = np.abs(self.explainer.shap_interaction_values(x))
        interaction_matrix = pd.DataFrame(shap_vals.mean(0),columns=list(x), index = list(x))
        for i in np.arange(interaction_matrix.shape[0]):
            interaction_matrix.iloc[i,i]=0
        return interaction_matrix



        




            