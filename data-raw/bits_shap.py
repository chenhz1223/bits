# SHAP interaction values for BART trees, as v0.1.0 computed them. Only save_python_scores.R uses this file
import copy
import numpy as np
import shap
from tqdm.auto import tqdm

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

def run_shap(tree,X):
    # signed SHAP interaction values of one tree: observations x variables x variables
    tree_dict=prepare_tree(tree,X)
    explainer = shap.TreeExplainer(dict(trees=[tree_dict]),feature_perturbation="tree_path_dependent")
    return explainer.shap_interaction_values(X)

def run_shap_draw(trees,X):
    # one posterior draw: sum the signed values over its trees, then absolute value, then mean over observations
    total=0
    for _,tree in trees.groupby('tree'):
        total=total+run_shap(tree,X)
    return np.abs(total).mean(0)

def run_shap_trees(trees,X,n_samples=0,use_abs=False,take_mean=False):
    # returns posterior draws x variables x variables
    draws=trees.groupby('posterior_sample')
    return np.stack([run_shap_draw(draw,X) for _,draw in tqdm(draws,desc="calculating interactions")])
