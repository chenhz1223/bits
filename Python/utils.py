LOAD_PYMC=False
EPS=1e-3
import shap
import pandas as pd
import numpy as np
import copy
import dask
from dask.diagnostics import ProgressBar
import numpy as np
import matplotlib.pyplot as plt
from numpy.random import RandomState
from numpy.testing import assert_almost_equal
from sklearn.model_selection import StratifiedShuffleSplit, GroupShuffleSplit, train_test_split, StratifiedGroupKFold
import copy
from tqdm.auto import tqdm
if LOAD_PYMC:
  import pymc as pm
  import pymc_bart as pmb
  from pymc_bart.tree import SplitNode
  from pymc_bart import get_idx_left_child, get_idx_right_child
from functools import reduce

np.bool = np.bool_

def rebuildTree(tree,X):
    variableNames=list(range(X.shape[1]))#X.columns
    def rebuild_tree_recurse(tree):
        node=dict(value=tree["value"].iloc[0],
                 n = tree['n'].iloc[0])
        if tree['var'].iloc[0]==-1:
            node['n_nodes']=1
            return node
        node['var']=tree['var'].iloc[0]#variableNames[tree['var'].iloc[0]-1]
        # print(node['var'])
        head_of_left_branch = tree.iloc[1:]
        left = rebuild_tree_recurse(head_of_left_branch)
        n_nodes_left = left['n_nodes']
        left['n_nodes'] = None
        node['left'] = left
        head_of_right_branch = tree.iloc[2+n_nodes_left-1:]
        right = rebuild_tree_recurse(head_of_right_branch)
        n_nodes_right = right['n_nodes']
        right['n_nodes'] = None
        node['right'] = right
        node['n_nodes']= 1 + n_nodes_left + n_nodes_right
        return node
    result = rebuild_tree_recurse(tree)
    result['n_nodes']=None
    return result

def preorderTraversal(root):
    answer = []
    preorderTraversalUtil(root, answer)
    return root,answer

def preorderTraversalUtil(root, answer):
    if root is None:
        return 
    if not (root.get("left",None) is None and root.get("right",None) is None):
        root['split_var']=root['var']#int(root['var'].replace("V",""))-1
    root['index']=answer[-1]['index']+1 if len(answer) else 0#['index']
    answer.append(root)
    preorderTraversalUtil(root.get("left",None), answer)
    preorderTraversalUtil(root.get("right",None), answer)
    return

def return_mean(x):
    if isinstance(x,np.ndarray): return x.mean()
    return x
    
def return_items(nodes, keys):
    return [(k,nodes[k]) for k in range(len(nodes))]

def cvt_tree(nodes):
    weights={k:nodes[k]['n'] for k in range(len(nodes))}
    keys=sorted(weights.keys())
    new_idx={k[1]:k[0] for k in enumerate(keys)}
    tree_items=return_items(nodes,keys)
    tree_dict={}
    tree_dict['children_left']={k:nodes[k].get('left',{}).get("index",-1) if nodes[k].get('split_var',False) else -1 for k in range(len(nodes))}
    tree_dict['children_right']={k:nodes[k].get('right',{}).get("index",-1) if nodes[k].get('split_var',False) else -1 for k in range(len(nodes))}
    tree_dict['children_default']=tree_dict['children_right'].copy()
    tree_dict['node_sample_weight']={k:float(v) for k,v in weights.items()}
    tree_dict['features']={k:nodes[k].get('split_var',-1)-1 if nodes[k].get('split_var',False) else -2 for k in range(len(nodes))}
    tree_dict['values']={k:nodes[k].get('value',-1) if not nodes[k].get('split_var',False) else -3 for k in range(len(nodes))}
    tree_dict['thresholds']={k:nodes[k].get('value',-1) if nodes[k].get('split_var',False) else -3 for k in range(len(nodes))}
    tree_dict={k:np.array(list(v.values())).reshape(-1,1) if k=='values' else np.array(list(v.values())) for k,v in tree_dict.items()}
    return tree_dict

def prepare_tree(tree,X):
    tree=rebuildTree(tree,X)#trees.query("chain==1&sample==1&tree==1")
    tree_new,nodes=preorderTraversal(copy.deepcopy(tree))
    tree_dict=cvt_tree(nodes)
    return tree_dict

def run_pymc_old(Y,X,batch_assignment,b_):
  # Y = mu+e
  batch_assignment=np.array(batch_assignment)
  b_=np.array(b_)
  Y=np.array(Y)
  coords = {
    "batch": b_,
    "obs_id": np.arange(len(batch_assignment)),
  }
  with pm.Model(coords=coords) as model:
      batch_assign = pm.Data("batch_assign", batch_assignment, dims="obs_id")
      b = pm.Normal("b", 0, sigma=3, dims="batch")
      mu_bart = pmb.BART("mu_bart", X, Y, m=30, alpha=0.3)#, response="mix"
      sigma = pm.HalfNormal("sigma", 1)
      mu_ = mu_bart+b[batch_assign]
      y = pm.Normal("y", mu_, sigma, observed=Y)
      idata = pm.sample(random_seed=12345)
  return idata

def run_pymc(Y,X,batch_assignment,b_):
  X_train=X
  Y_train=Y
  tune=draws=500
  RANDOM_SEED = 12
  #batch_assignment = df["batch.assignment"].values-1
  coords=dict(batch=np.unique(batch_assignment),
              obs_id=np.arange(len(X_train)))
  with pm.Model(coords=coords) as model:
      batch_assign = pm.MutableData("batch_assign", batch_assignment, dims="obs_id")
      b = pm.Normal("b", 0, sigma=3, dims="batch")
      mu_bart = pmb.BART("mu_bart", X, Y, m=10, alpha=0.8)
      sigma = pm.HalfNormal("sigma", 1)
      mu_ = pm.Deterministic("mu_", mu_bart+b[batch_assign])
      y = pm.Normal("y", mu_, sigma, observed=Y, shape=mu_.shape)
      idata = pm.sample(random_seed=RANDOM_SEED,cores=4,chains=4, tune=tune,draws=draws)

  tree_df = pd.DataFrame(list(mu_bart.owner.op.all_trees))
  return tree_df

def return_items_pymc(tree, keys):
    return [(k,tree.get_node(k)) for k in sorted(keys)]

def cvt_tree_pymc(tree,X):
    X_add=[]
    weights={k:0. for k in sorted(tree.tree_structure.keys())}
    parent_nodes={}
    for i in range(len(X)):
        x=X[i]
        current_node = tree.get_node(0)
        node_idx=0
        node_list=[]
        while current_node.idx_split_variable!=-1:
            weights[node_idx]+=1
            split_variable = current_node.idx_split_variable
            if x[split_variable] <= current_node.value:
                left_child = get_idx_left_child(node_idx)
                parent_nodes[left_child] = node_idx
                node_idx = left_child
                current_node = tree.get_node(left_child)
            else:
                right_child = get_idx_right_child(node_idx)
                parent_nodes[right_child] = node_idx
                node_idx = right_child
                current_node = tree.get_node(right_child)
        weights[node_idx]+=1

    for k in list(weights.keys()): 
        if weights[k]==0: 
            current_node=tree.get_node(k)
            if current_node.idx_split_variable==-1:
                rules=[]
                while k!=-1:
                    weights[k]+=1
                    prev_k=k
                    k=parent_nodes.get(prev_k,-1)#current_node.get_idx_parent_node()
                    if k!=-1: current_node=tree.get_node(k)
                    rules.append((current_node.idx_split_variable,current_node.value,np.argmax([get_idx_left_child(k)==prev_k,get_idx_right_child(k)==prev_k])))
                x_new=np.zeros_like(x)
                for ft,v,is_right in rules:
                    x_new[ft]=v+EPS if is_right else v-EPS
                X_add.append(x_new)

    keys=sorted(weights.keys())
    
    new_idx={k[1]:k[0] for k in enumerate(keys)}
    tree_items=return_items_pymc(tree,keys)
    tree_dict={}
    tree_dict['children_left']={k:new_idx.get(get_idx_left_child(k),-1) if v.idx_split_variable!=-1 else -1 for k,v in tree_items}
    tree_dict['children_right']={k:new_idx.get(get_idx_right_child(k),-1) if v.idx_split_variable!=-1 else -1 for k,v in tree_items}
    tree_dict['children_default']=tree_dict['children_right'].copy()
    tree_dict['node_sample_weight']={k:float(v) for k,v in weights.items()}
    tree_dict['features']={k:v.idx_split_variable if v.idx_split_variable!=-1 else -2 for k,v in tree_items}
    tree_dict['values']={k:return_mean(v.value) if v.idx_split_variable==-1 else -3 for k,v in tree_items}
    tree_dict['thresholds']={k:v.value if v.idx_split_variable!=-1 else -3 for k,v in tree_items}
    tree_dict={k:np.array(list(v.values())).reshape(-1,1) if k=='values' else np.array(list(v.values())) for k,v in tree_dict.items()}
    return tree_dict, X_add
    
def return_mean(x):
    if isinstance(x,np.ndarray): return x.mean()
    return x

def return_items_pymc(tree, keys):
    return [(k,tree.get_node(k)) for k in sorted(keys)]

def return_shap_iteration(tree,X,sample_mean=True):
    tree_dict,X_add = cvt_tree_pymc(tree,X)
    model=dict(trees=[tree_dict])
    explainer = shap.TreeExplainer(model,feature_perturbation="tree_path_dependent")
    shap_vals=explainer.shap_values(np.vstack([X]+X_add),check_additivity=False)[:len(X)]
    shap_int=explainer.shap_interaction_values(np.vstack([X]+X_add))[:len(X)]
    if sample_mean: shap_vals,shap_int=np.abs(shap_vals).mean(0),np.abs(shap_int).mean(0)
    return shap_int
  
def return_shap_pymc_iter_chain(idata,X,iter_=0,chain=0,n_tree=0):
  shap_int_list=[dask.delayed(return_pymc_int)(idata.sample_stats.bart_trees[chain,iter_,i].item(),X) for i in range(n_tree if n_tree else idata.sample_stats.bart_trees.shape[2])]#tqdm.t,desc="tree"
  return shap_int_list
    
def return_shap_pymc_old(idata,X,n_samples=30,use_abs=False,take_mean=False): 
  n_chain,n_iter,n_tree=idata.sample_stats.bart_trees.shape
  shap_ints=[]
  for i in range(n_iter if not n_samples else n_samples):
    shap_ints.append([])
    for j in range(n_chain):
        shap_ints[-1].append([])
        for k in range(n_tree):
            shap_ints[-1][-1].append(dask.delayed(return_pymc_int)(idata.sample_stats.bart_trees[j,i,k].item(),X))
  with ProgressBar():
    shap_ints=dask.compute(*shap_ints,num_workers=8,scheduler='threading')
  shap_ints=np.stack(shap_ints)
  if use_abs: shap_ints=np.abs(shap_ints)
  if take_mean: shap_ints=shap_ints.mean(1)
  return shap_ints

def return_shap_pymc(tree_df,X):
  # from tqdm.auto import tqdm
  tqdm.pandas(desc="calculating interactions")
  n_nodes_df=tree_df.applymap(lambda x: len(x.tree_structure))
  X = df[[col for col in df.columns if 'V' in col]].values
  trees_shap_int = tree_df[(n_nodes_df>3).sum(1)>0].progress_applymap(lambda tree: return_shap_iteration(tree,X))
  return trees_shap_int

def run_shap(tree,X,sample_mean=True):
    tree_dict=prepare_tree(tree,X)
    explainer = shap.TreeExplainer(dict(trees=[tree_dict]),feature_perturbation="tree_path_dependent")
    # shap_vals,shap_int=explainer.shap_values(X,check_additivity=False),explainer.shap_interaction_values(X)
    # if sample_mean: shap_vals,shap_int=np.abs(shap_vals).mean(0),np.abs(shap_int).mean(0)
    return np.abs(explainer.shap_interaction_values(X)).mean(0) #shap_vals,shap_int

def run_shap_trees(trees,X,n_samples=0,use_abs=False,take_mean=False):
  tqdm.pandas(desc="calculating interactions")
  shap_ints=trees.groupby(['posterior_sample','tree']).progress_apply(lambda tree: run_shap(tree,X))
  return shap_ints


def get_correlation(tree_df):
  n_nodes_df=tree_df.applymap(lambda x: len(x.tree_structure))
  return ((n_nodes_df>3).sum(1)>0).sum()/n_nodes_df.shape[0]

def interaction_matrix(tree_df):
  n_nodes_df=tree_df.applymap(lambda x: len(x.tree_structure))
  trees_shap_int = tree_df[(n_nodes_df>3).sum(1)>0].progress_applymap(return_shap_iteration)
  interaction_matrices=trees_shap_int.apply(np.mean,axis=1)
  return np.stack(interaction_matrices.tolist()).mean(0)


def dat_split(x, y, group, method = None, testSize = 0.2, random_state = 42):
    if method == None:   
        train_x, test_x, train_y, test_y = train_test_split(x, y, test_size = testSize, random_state = random_state)
        train_group, test_group = None, None
    elif method == "within":
        CV = StratifiedShuffleSplit(random_state=random_state, test_size=testSize)
        train_idx,test_idx=next(CV.split(x, group))
        train_x, test_x, train_y, test_y = x.iloc[train_idx], x.iloc[test_idx], y.iloc[train_idx], y.iloc[test_idx]
        train_group, test_group = group.iloc[train_idx], group.iloc[test_idx]
    elif method == "outside" and len(np.unique(y)) > 2:
        CV = GroupShuffleSplit(random_state=random_state, test_size=testSize)
        train_idx,test_idx=next(CV.split(x, y, groups=group))
        train_x, test_x, train_y, test_y = x.iloc[train_idx], x.iloc[test_idx], y.iloc[train_idx], y.iloc[test_idx]
        train_group, test_group = group.iloc[train_idx], group.iloc[test_idx]
    elif method == "outside": 
        CV = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=random_state)
        for fold_ind, (train_idx, test_idx) in enumerate(CV.split(x, y, group)):
            train_x, test_x, train_y, test_y = x.iloc[train_idx], x.iloc[test_idx], y.iloc[train_idx], y.iloc[test_idx]
            train_group, test_group = group.iloc[train_idx], group.iloc[test_idx]
            if test_y.mean() > 0: break
        if test_y.mean() == 0: raise ValueError("No positive class in test set, resimulate!")
    else: 
        raise ValueError("method should be one of 'within', 'outside' or None")
    return train_x, test_x, train_y, test_y, train_group, test_group