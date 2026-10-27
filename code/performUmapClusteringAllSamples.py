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
import pandas as pd

rawdata = os.path.join(os.sep, 'media','zjpeters','Expansion','sleepDepXeniumHippocampus','rawdata')
derivatives = os.path.join(os.sep, 'media','zjpeters','Expansion','sleepDepXeniumHippocampus','derivatives')

#%% load newly processed samples and check selection

locOfTsvFile = os.path.join('/','media','zjpeters','Expansion','sleepDepXeniumHippocampus', 'participants.tsv')
participants = pd.read_csv(locOfTsvFile, delimiter='\t')

experiment = {'sample-id': participants['participant_id'].to_numpy(),
                    'rotation': participants['deg_rot'].to_numpy(),
                    'experimental-group': participants['sleep_dep'].to_numpy(),
                    'flip': participants['flip'].to_numpy(),
                    'sex': participants['sex'].to_numpy()}

processedSamples = {}

for sampleIdx in range(len(experiment['sample-id'] )):
    processedSamples[sampleIdx] = stanly.loadProcessedXeniumSample(os.path.join(derivatives, f"{experiment['sample-id'][sampleIdx]}_hippocampus"))
    clusterInfo = pd.read_csv(os.path.join(derivatives, f'{processedSamples[sampleIdx]["sampleID"]}_cluster_information.csv'))
    processedSamples[sampleIdx]['cluster_labels'] = clusterInfo['cluster_labels']
    processedSamples[sampleIdx]['silhouette_values'] = clusterInfo['silhouette_values']
    processedSamples[sampleIdx]['cluster_colors'] = np.array([clusterInfo['color_r'], clusterInfo['color_g'], clusterInfo['color_b'], clusterInfo['color_alpha']]).T
    # cluster_regions = pd.read_csv(os.path.join(derivatives, 'clusterAssociationCsvs', f'{processedSamples[sampleIdx]["sampleID"]}_cluster_associations_cell_types.csv'), header=None)
    # processedSamples[sampleIdx]['cluster_region'] = np.squeeze(np.array(cluster_regions[1]))
    
    
#%% prepare cells for umap

allCells = np.empty([len(processedSamples[0]['geneList']),0])
allClusters = np.empty(0, dtype='str')
sampleList = np.empty(0,dtype='int32')
allCoordinates = np.empty([0,2])
allClusterLabels = np.empty(0, dtype='int32')
for actSample in range(len(processedSamples)):
    allCells = np.append(allCells, processedSamples[actSample]['geneMatrixLog2'].todense(), axis=1)
    sampleList = np.append(sampleList, np.zeros(len(processedSamples[actSample]['processedTissuePositionList']), dtype='int32').T + actSample)
    clusterList = [] #np.empty([len(maleSamples[actSample]['cluster_labels']),1], dtype='str')
    for cluster in processedSamples[actSample]['cluster_labels'].to_numpy():
        clusterList.append(processedSamples[actSample]['cluster_region'][cluster])
    allClusters = np.append(allClusters, clusterList)
    allClusterLabels = np.append(allClusterLabels, processedSamples[actSample]['cluster_labels'].to_numpy())
#%% run umap on sample

reducer = umap.UMAP(random_state=42)

embedding = reducer.fit_transform(np.array(allCells).T)

#%% plot embedding

plt.figure()
plt.scatter(embedding[:,0], embedding[:,1], s=2, c=allClusterLabels, cmap='tab20b', linewidth=0)
plt.show()
















