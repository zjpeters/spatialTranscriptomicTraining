#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Aug  4 16:27:36 2026

@author: zjpeters
"""
import os
import pandas as pd
import sys
sys.path.insert(0, "/home/zjpeters/Documents/stanly/code")
import stanly
from matplotlib import pyplot as plt
sourcedata = os.path.join('/','media','zjpeters','Expansion','sorXeniumJyoti','sourcedata')
rawdata = os.path.join('/','media','zjpeters','Expansion', 'trainingST','rawdata')
derivatives = os.path.join('/','media','zjpeters','Expansion', 'trainingST','derivatives')

#%% load newly processed samples and check selection
participants = pd.read_csv(os.path.join('/','media','zjpeters','Expansion','sorXeniumJyoti', 'rawdata', 'participants.tsv'), delimiter='\t')

experiment = {'sample-id': participants['participant_id'].to_numpy(),
                    'rotation': participants['deg_rot'].to_numpy(),
                    'experimental-group': participants['sor'].to_numpy(),
                    'flip': participants['flip'].to_numpy()}

# for subID in participants['participant_id']:
#     print(subID)

# for sampleIdx in range(len(participants['participant_id'])):
#     print(sampleIdx)
processedSamples = {}
for sampleIdx, subID in enumerate(participants['participant_id']):
    processedSamples[sampleIdx] = stanly.loadProcessedXeniumSample(os.path.join(rawdata, subID))

#%% use selectGenePatterns to identify gene patterns

geneList = stanly.selectGenePatterns(processedSamples[0], k=2)

#%% display genes from geneList
plt.close('all')
for gene in geneList:
    stanly.viewGeneInProcessedSample(processedSamples[0], gene)
    
#%% use specific lists for visualization

specificList = ['Arc', 'Egr2', 'Dcn']
for gene in specificList:
    stanly.viewGeneInProcessedSample(processedSamples[0], gene)
    