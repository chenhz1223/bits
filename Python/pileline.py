"""
This module contains code for data processing using pandas library.
"""

import pandas as pd
import numpy as np
#from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
#from sklearn.model_selection import StratifiedShuffleSplit, GroupShuffleSplit, train_test_split
import dask
from dask.diagnostics import ProgressBar
import os
#import shap
from bits_rf import dat_split, RfInteraction

np.bool = np.bool_


def return_RF_int_out(csv="/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "outside")
    rf = RfInteraction()
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    return rf.get_interaction()


def return_RF_int_in(csv="/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "within")
    rf = RfInteraction()
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    return rf.get_interaction()

def return_RF_score_out(csv="/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "outside")
    rf = RfInteraction()
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    return rf.evaluate(test_x, test_y)

    # try:
    #     return rf.evaluate(test_x, test_y)
    # except:
    #     return np.nan
    
def return_RF_score_in(csv="/Users/shaunzhao/git/InteractionExtraction/rareCase/1.csv"):
    df = pd.read_csv(csv).iloc[:,1:]
    train_x, test_x, train_y, test_y, train_group, test_group = dat_split(df[[f"V{i}" for i in range(1,5)]], df['Y'], df['batch.assignment'], method = "within")
    rf = RfInteraction()
    rf.fit(train_x=train_x, train_y=train_y, group=train_group)
    return rf.evaluate(test_x, test_y)


if __name__ == "__main__":
    import dask
    import pandas as pd
    from dask.diagnostics import ProgressBar
    with ProgressBar():
        normalBasic=dask.compute(*[dask.delayed(return_RF_score_out)(f"/Users/czhao20/git/InteractionExtraction/normalBasic/{i+1}.csv") for i in range(100)],scheduler="processes",num_workers=6)

    #pd.to_pickle(normalBasic,"rf_ints_test_normalBasic.pkl")
    print(normalBasic)