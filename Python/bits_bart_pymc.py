import pymc as pm 
import pymc_bart as pmb
import arviz as az
import shap, tqdm
import numpy as np
import pandas as pd
from pymc_bart.tree import Node, Tree, get_idx_left_child, get_idx_right_child
from utils import return_shap_iteration, cvt_tree_pymc


class BARTInteraction:
    def __init__(self, X, y, batch, n_trees=50, n_samples=2000, n_burn=1000, n_tune=1000, n_chains=4, n_jobs=4, alpha=2, beta=2):
        self.X = X
        self.y = y
        self.batch = batch
        self.n_trees = n_trees
        self.n_samples = n_samples
        self.n_burn = n_burn
        self.n_tune = n_tune
        self.n_chains = n_chains
        self.n_jobs = n_jobs
        self.alpha = alpha
        self.beta = beta
        self.model = None
        self.trace = None
        self.preds = None

    def fit(self, separate_trees=False, tune=1000, draws=500, random_seed=11):
        coords = dict(
            batch = np.unique(self.batch),
            obs_id = np.arange(self.X.shape[0])
        )
        with pm.Model(coords = coords):
            batch_assign = pm.MutableData("batch_assign", self.batch, dims = "obs_id")
            b = pm.Normal("b", mu = 0, sigma = 1, dims = "batch")
            mu_bart = pmb.BART("mu_bart", X = self.X, y = self.y, m = self.n_trees, 
                               alpha = self.alpha, beta = self.beta, separate_trees = separate_trees)
            sigma = pm.HalfNormal("sigma", 1)
            mu_ = pm.Deterministic("mu_", mu_bart + b[batch_assign])
            y = pm.Normal("y", mu = mu_, sigma = sigma, observed = self.y, shape=mu_.shape)
            idata = pm.sample(random_seed=random_seed, cores = 4, chains = 4, tune = tune, draws = draws)

        tree_list = []
        for tree in mu_bart.owner.op.all_trees:
            flattened_tree = tree.flatten()
            tree_list.append(flattened_tree)

        self.tree_df = pd.DataFrame(tree_list)

        self.model = mu_bart


    def get_interactions(self):
        tqdm.pandas(desc="Calculating SHAP interactions")
        X = self.X.values
        n_nodes_df=self.tree_df.applymap(lambda x: len(x.tree_structure))
        trees_shap_int = self.tree_df[(n_nodes_df>3).sum(1)>0].progress_applymap(return_shap_iteration)
        interaction_matrices=trees_shap_int.apply(np.mean,axis=1)
        return np.stack(interaction_matrices.tolist()).mean(0)

    def evaluate(self, test_x, test_y):
        preds = self.predict(test_x)
        return np.mean((preds - test_y)**2)