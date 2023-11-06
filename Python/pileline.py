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
    from os import listdir
    with ProgressBar():
        normalBasicPath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/normalBasic/"
        normalBasicScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{normalBasicPath}{i}") for i in listdir(normalBasicPath) if i.endswith(".csv")],scheduler="processes",num_workers=6)
        # normalBinary, diffBatchEffect, diffBatchEffectBinary, moreSampleSize, moreSampleSizeBinary, rareCase, smallSampleSize, smallSampleSizeBinary, strongerInteraction, strongerInteractionBinary
        diffBatchEffectPath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/diffBatchEffect/"
        diffBatchEffectScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{diffBatchEffectPath}{i}") for i in listdir(diffBatchEffectPath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

        diffBatchEffectBinaryPath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/diffBatchEffectBinary/"
        diffBatchEffectBinaryScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{diffBatchEffectBinaryPath}{i}") for i in listdir(diffBatchEffectBinaryPath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

        moreSampleSizePath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/moreSampleSize/"
        moreSampleSizeScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{moreSampleSizePath}{i}") for i in listdir(moreSampleSizePath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

        moreSampleSizeBinaryPath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/moreSampleSizeBinary/"
        moreSampleSizeBinaryScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{moreSampleSizeBinaryPath}{i}") for i in listdir(moreSampleSizeBinaryPath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

        rareCasePath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/rareCase/"
        rareCaseScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{rareCasePath}{i}") for i in listdir(rareCasePath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

        smallSampleSizePath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/smallSampleSize/"
        smallSampleSizeScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{smallSampleSizePath}{i}") for i in listdir(smallSampleSizePath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

        smallSampleSizeBinaryPath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Data/smallSampleSizeBinary/"
        smallSampleSizeBinaryScore=dask.compute(*[dask.delayed(return_RF_score_out)(f"{smallSampleSizeBinaryPath}{i}") for i in listdir(smallSampleSizeBinaryPath) if i.endswith(".csv")],scheduler="processes",num_workers=6)

    outputPath = "/Users/czhao20/Library/CloudStorage/OneDrive-UniversityofTennessee/Rprojects/InteractionExtraction/Results/RF/outside/"
    pd.to_pickle(normalBasicScore,f"{outputPath}normalBasicScore.pkl")
    pd.to_pickle(diffBatchEffectScore,f"{outputPath}diffBatchEffectScore.pkl")
    pd.to_pickle(diffBatchEffectBinaryScore,f"{outputPath}diffBatchEffectBinaryScore.pkl")
    pd.to_pickle(moreSampleSizeScore,f"{outputPath}moreSampleSizeScore.pkl")
    pd.to_pickle(moreSampleSizeBinaryScore,f"{outputPath}moreSampleSizeBinaryScore.pkl")
    pd.to_pickle(rareCaseScore,f"{outputPath}rareCaseScore.pkl")
    pd.to_pickle(smallSampleSizeScore,f"{outputPath}smallSampleSizeScore.pkl")
    pd.to_pickle(smallSampleSizeBinaryScore,f"{outputPath}smallSampleSizeBinaryScore.pkl")

