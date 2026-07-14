#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Jul 14 16:17:44 2026

@author: zjpeters
"""
import os
import sys
sys.path.insert(0, "/home/zjpeters/Documents/stanly/code")
import stanly
import umap
from matplotlib import pyplot as plt
import numpy as np

rawdata = os.path.join(os.sep, 'media','zjpeters','Expansion','trainingST','rawdata')
derivatives = os.path.join(os.sep, 'media','zjpeters','Expansion','trainingST','derivatives')

#%% load single xenium sample

sample = stanly.loadProcessedXeniumSample(os.path.join(rawdata, 'sub-9L'))

#%% run umap on sample

reducer = umap.UMAP(random_state=42)

embedding = reducer.fit_transform(np.array(sample['geneMatrixLog2'].todense()).T)

#%% plot embedding

plt.figure()
plt.scatter(embedding[:,0], embedding[:,1], s=2, linewidth=0)
plt.show()

#%% try spectral clustering

clusterInfo = stanly.performSpectralClustering(sample, k=25, kNN_for_similarity=20)

#%% plot clusters in original space

# plot each cluster in new window
for k in range(25):
    clusterIdx = np.where(clusterInfo['cluster_labels'] == k)[0]
    plt.figure()
    plt.imshow(sample['tissueImageProcessed'], cmap='gray_r')
    plt.scatter(sample['processedTissuePositionList'][clusterIdx,0], sample['processedTissuePositionList'][clusterIdx,1], s=2, linewidth=0)
    plt.show()
    plt.savefig(os.path.join(derivatives, f'cluster_{k}_on_sample.png'))















