from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.metrics import mean_squared_error, roc_auc_score
from utils import dat_split
import pandas as pd
import numpy as np
import shap

np.bool = np.bool_
    
class RfInteraction:
    def __init__(self, random_state = 42) -> None:
        self.random_state = random_state
        self.model = None
        self.is_classifier=False

    def fit(self, train_x, train_y, n_estimators = 100, max_depth = 5, min_samples_leaf = 5, 
        min_samples_split = 5, max_features = 0.5, random_state = 42):
        self.train_x = train_x
        self.train_y = train_y
        if len(np.unique(self.train_y)) == 2:
            self.is_classifier = True
            self.model = RandomForestClassifier(n_estimators = n_estimators, max_depth = max_depth, 
                                                min_samples_leaf = min_samples_leaf, 
                                                min_samples_split = min_samples_split, max_features = max_features, random_state = random_state)
        else:
            self.model = RandomForestRegressor(n_estimators = n_estimators, max_depth = max_depth, 
                                               min_samples_leaf = min_samples_leaf, min_samples_split = min_samples_split, 
                                               max_features = max_features, random_state = random_state)
        self.model.fit(self.train_x, self.train_y.ravel())
    
    def evaluate(self, test_x, test_y):
        y_pred = self.model.predict(test_x)
        if self.is_classifier:
            return roc_auc_score(test_y, y_pred)
        else:
            return mean_squared_error(test_y, y_pred)
        
    def get_interaction(self):
        x = self.train_x
        explainer = shap.TreeExplainer(self.model, feature_perturbation="tree_path_dependent")
        shap_vals = np.abs(explainer.shap_interaction_values(x))
        self.shap_vals = shap_vals
        if self.is_classifier: self.shap_vals=self.shap_vals[1, ...]
        interaction_matrix = pd.DataFrame(self.shap_vals.mean(0),columns=list(x), index = list(x))
        for i in np.arange(interaction_matrix.shape[0]):
            for j in range(i+1):
                interaction_matrix.iloc[i,j]=0
        interaction_matrix = interaction_matrix.stack().reset_index()
        interaction_matrix.columns = ['feature1', 'feature2', 'interaction_value']
        interaction_matrix = interaction_matrix.sort_values(by='interaction_value', ascending=False)
        interaction_matrix = interaction_matrix[interaction_matrix["interaction_value"] != 0]
        return interaction_matrix

def return_interaction(csv="/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "outside")
    rf = RfInteraction(method = "outside")
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    return rf.get_interaction()

def get_top_interaction(interaction_matrix):
    int_np=(np.vstack(np.where(interaction_matrix>=sorted(interaction_matrix.values.flatten())[-4]))+1)
    return np.unique(int_np.T,axis=0)





            