from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.metrics import mean_squared_error, roc_auc_score
from utils import dat_split
import pandas as pd
import numpy as np
import shap

np.bool = np.bool_
    
class RfInteraction:
    def __init__(self, method = None, random_state = 42, testSize = 0.2) -> None:
        self.method = method
        self.random_state = random_state
        self.testSize = testSize
        self.model = None
        self.is_classifier=False
        #self.explainer = shap.TreeExplainer(self.model, feature_perturbation="tree_path_dependent")

    def fit(self, train_x, train_y, group = None,
        n_estimators = 100, max_depth = 5, min_samples_leaf = 5, 
        min_samples_split = 5, max_features = 0.5, random_state = 42):
        
        self.train_x = train_x
        self.train_y = train_y
        self.group = group
        # if y is binary, use random forest classifier, else use random forest regressor
        # print(np.unique(self.train_y))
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
    
    # get the model evaluation, if regression, return mean squared error, if classification, return auc score
    def evaluate(self, test_x, test_y):
        y_pred = self.model.predict(test_x)
        if self.is_classifier:
            return roc_auc_score(test_y, y_pred)
        else:
            return mean_squared_error(test_y, y_pred)
    
    # get interaction matrix
    def get_interaction(self):
        x = self.train_x
        explainer = shap.TreeExplainer(self.model, feature_perturbation="tree_path_dependent")
        shap_vals = np.abs(explainer.shap_interaction_values(x))
        self.shap_vals = shap_vals
        if self.is_classifier: self.shap_vals=self.shap_vals[1, ...]
        # print(shap_vals.mean(0).shape)
        interaction_matrix = pd.DataFrame(self.shap_vals.mean(0),columns=list(x), index = list(x))
        for i in np.arange(interaction_matrix.shape[0]):
            interaction_matrix.iloc[i,i]=0
        return interaction_matrix

def return_interaction(csv="/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    # print(df.head())
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "outside")
    rf = RfInteraction(method = "outside")
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    return rf.get_interaction()

def get_top_interaction(interaction_matrix):
    int_np=(np.vstack(np.where(interaction_matrix>=sorted(interaction_matrix.values.flatten())[-4]))+1)
    return np.unique(int_np.T,axis=0)

# test script
if __name__ == "__main__":
    import dask
    import pandas as pd
    from dask.diagnostics import ProgressBar
    #with ProgressBar():
        #interaction_matrices=dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/rareCase/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # diffBatch=dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/diffBatchEffect/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # diffBatchBinary = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/diffBatchEffectBinary/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # moreSampleSize = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/moreSampleSize/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # moreSampleSizeBinary = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/moreSampleSizeBinary/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # #moreVarBasic = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/moreVarBasic/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # normalBasic = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/normalBasic/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # normalBinary = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/normalBinary/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # strongerInteraction = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/strongerInteraction/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
        # strongerInteractionBinary = dask.compute(*[dask.delayed(return_interaction)(f"/Users/shaunzhao/git/InteractionExtraction/strongerInteractionBinary/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)
    # pd.to_pickle(interaction_matrices,"rf_ints_test_rareCase.pkl")
    # pd.to_pickle(diffBatch,"rf_ints_test_diffBatch.pkl")
    # pd.to_pickle(diffBatchBinary,"rf_ints_test_diffBatchBinary.pkl")
    # pd.to_pickle(moreSampleSize,"rf_ints_test_moreSampleSize.pkl")
    # pd.to_pickle(moreSampleSizeBinary,"rf_ints_test_moreSampleSizeBinary.pkl") 
    #pd.to_pickle(moreVarBasic,"rf_ints_test_moreVarBasic.pkl")
    # pd.to_pickle(normalBasic,"rf_ints_test_normalBasic.pkl")
    # pd.to_pickle(normalBinary,"rf_ints_test_normalBinary.pkl")
    # pd.to_pickle(strongerInteraction,"rf_ints_test_strongerInteraction.pkl")
    # pd.to_pickle(strongerInteractionBinary,"rf_ints_test_strongerInteractionBinary.pkl")
    # read 1.csv from the same folder, remove the first column
    df = pd.read_csv("/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv").iloc[:,1:]
    # # print(df.head())
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "outside")
    print(test_group)
    # rf = RfInteraction(method = "within")
    # rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    
    # #print(rf.get_accuracy(test_x, test_y))
    # print(rf.get_interaction())
    # print(rf.shap_vals.shape)

        
    #pd.read_pickle("rf_ints_test.pkl")
    # ints=pd.read_pickle("rf_ints_test.pkl")
    # print(len(ints))
    # ints[0].values.flatten()
    # int_np=(np.vstack(np.where(ints[0]>=sorted(ints[0].values.flatten())[-4]))+1)
    # np.unique(int_np.T,axis=0)
    # print(np.unique(int_np.T, axis=0))
    # print(get_top_interaction(ints[0]))




            