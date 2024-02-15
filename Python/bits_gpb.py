import gpboost as gpb
import numpy as np
import pandas as pd
import shap
from bits_rf import dat_split
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import mean_squared_error, roc_auc_score

class GPBoostInteraction:
    def __init__(self,scan=False,use_coords=False,random_state=42,boosting_type='gbdt'):
        self.scan=scan
        self.use_coords=use_coords
        self.random_state=random_state
        self.boosting_type=boosting_type
        self.is_classifier=False
    
    def fit(self, train_x, train_y, train_groups, train_coords=None):
        self.train_x = train_x
        self.train_y = train_y
        self.train_groups = train_groups
        self.train_coords = train_coords
        data_train = gpb.Dataset(self.train_x, self.train_y)
        self.is_classifier = True if len(np.unique(self.train_y)) == 2 else False

        #self.gp_model = gpb.GPModel(group_data=self.train_groups, likelihood="gaussian", gp_coords=self.train_coords.values if self.use_coords else None,cov_function="exponential")
        self.gp_model = gpb.GPModel(group_data = self.train_groups, likelihood = "gaussian" if not self.is_classifier else "bernoulli_logit", 
                                    gp_coords = self.train_coords.values if self.use_coords else None, cov_function = "exponential")
        params = {'learning_rate': 1e-1, 'min_data_in_leaf': 10, #'objective': "binary",
                  'verbose': 0}
        if self.boosting_type!='gbdt':
            assert self.boosting_type in ['rf','dart']
            params['boosting']=self.boosting_type
        params['n_jobs']=1
        num_boost_round = 600
        
        if self.scan:
            param_grid_small = {'learning_rate': [0.1,0.01,0.001], 'min_data_in_leaf': [20,50,100],
                                'max_depth': [5,10,15], 'max_bin': [255,1000], 'use_nesterov_acc': [False,True]}
            opt_params = gpb.grid_search_tune_parameters(param_grid=param_grid_small,
                                                         params=params,
                                                         num_try_random=15,
                                                         folds=list(GroupShuffleSplit(random_state=42).split(self.train_x,self.train_y,self.train_groups)),
                                                         gp_model=self.gp_model,
                                                         use_gp_model_for_validation=True,
                                                         train_set=data_train,
                                                         verbose_eval=1,
                                                         num_boost_round=num_boost_round,#50 
                                                         early_stopping_rounds=10,
                                                         seed=1,
                                                         metrics='root_mean_squared_error') 

            params=opt_params['best_params']

        self.gpm = gpb.train(params=params,
                train_set=data_train,
                gp_model=self.gp_model,
                num_boost_round=num_boost_round
                )
        
    def predict_proba(self, test_x, test_groups, coords_test=None):
        y_pred = self.gpm.predict(data=test_x, group_data_pred=test_groups, gp_coords_pred=coords_test.values if self.use_coords else None,
                            predict_var=True, raw_score=False)['response_mean']
        return y_pred
    
    # get prediction accuracy
    def evaluate(self, test_x, test_y, test_groups, coords_test=None):
        y_pred = self.predict_proba(test_x, test_groups, coords_test)
        if self.is_classifier:
            return roc_auc_score(test_y, y_pred)
        else:
            return mean_squared_error(test_y, y_pred)
    
    def get_interaction(self):
        x = self.train_x
        explainer = shap.TreeExplainer(self.gpm, feature_perturbation="tree_path_dependent")
        shap_vals = np.abs(explainer.shap_interaction_values(x, self.train_groups))
        self.shap_vals = shap_vals
        interaction_matrix = pd.DataFrame(shap_vals.mean(0),columns=list(x), index = list(x))
        for i in np.arange(interaction_matrix.shape[0]):
            interaction_matrix.iloc[i,i]=0
            for j in range(i):
                interaction_matrix.iloc[i,j] = 0
        interaction_matrix = interaction_matrix.stack().reset_index()
        interaction_matrix.columns = ['feature1', 'feature2', 'interaction_value']
        interaction_matrix = interaction_matrix.sort_values(by='interaction_value', ascending=False)
        interaction_matrix = interaction_matrix[interaction_matrix["interaction_value"] != 0]
        return interaction_matrix
    
def return_interaction(csv="~/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    # print(df.head())
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "within")
    gpb_int = GPBoostInteraction(scan=False,use_coords=False)
    gpb_int.fit(train_x, train_y, train_group)
    return gpb_int.get_interaction()
# test code
if __name__ == "__main__":
    df = pd.read_csv("~/git/InteractionExtraction/rareCase/1.csv").iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "within")
    gpb_int = GPBoostInteraction(scan=True,use_coords=False)
    gpb.GPModel(group_data=train_group, likelihood="bernoulli_logit")
    print(train_y)
    gpb_int.fit(train_x, train_y, train_group)
    print(gpb_int.get_interaction())
    # print(gpb_int.predict_proba(test_x, test_group))
    # print(gpb_int.get_accuracy(test_x, test_y, test_group))

