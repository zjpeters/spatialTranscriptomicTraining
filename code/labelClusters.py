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
import numpy as np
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
    # update to where you have your "{subjectID}_cluster_information.csv
#%%  recreate the figures above, but sorted based on cluster region ID

regionalClusters = ['CA1', 'CA2', 'CA3', 'DG', 'DG hilus']
regionalGenes = ['Slc17a7', 'Wfs1', 'Slit2', 'Prox1', 'Calb2']
# plt.close('all')
nsdN = 1
sdN = 1

def associateGenesWithClusters(processedSample, clusterIDs, geneList, markerSize=1, figureSize=None, saveDir=None):
    geneMatrixZScore = processedSample['geneMatrixLog2'].todense()
    geneMatrixZScore = (geneMatrixZScore - np.mean(geneMatrixZScore, axis=0))/np.std(geneMatrixZScore, axis=0)

    # nOfClusters = 0
    # for tempClust in processedSample['cluster_region']:
    #     if tempClust in regionalClusters:
    #         nOfClusters += 1
    # plt.close('all')
    nOfClusters = len(np.unique(clusterIDs))
    # original figure size = (7.2,3.6)
    fig,ax = plt.subplots(len(geneList)+1, nOfClusters, figsize=figureSize)
    meanZScoreMatrix = np.zeros([len(geneList), nOfClusters])
    columnIdx = 0
    for clusterK in range(nOfClusters):
        # # if clusterK in ['CA1', 'CA2', 'CA3', 'DG', 'DG/CA4']:
        # #     continue
        # regionIdx = np.where(processedSample['cluster_region'] == clusterK)[0]            
        # clusterColor = regionalColorListDict[clusterK]
        # for i in regionIdx:
            # if processedSample["cluster_region"][i] == 'DG hilus':
            #     clusterTitle = 'DG hilus'
            # elif processedSample["cluster_region"][i] == 'neurons':
            #     clusterTitle = 'interneurons'
            # elif processedSample["cluster_region"][i] == 'sparse':
            #     clusterTitle = 'unlabeled'
            # else:
        clusterTitle = clusterK

        ax[0,columnIdx].tick_params(
            axis='both',          # changes apply to the x-axis
            which='both',      # both major and minor ticks are affected
            bottom=False,      # ticks along the bottom edge are off
            top=False,         # ticks along the top edge are off
            labelbottom=False,
            left=False,
            labelleft=False)
        
        clusterIdx = np.where(clusterIDs == clusterK)[0]
        ax[0,columnIdx].imshow(processedSample['tissueImageProcessed'],cmap='gray_r')
        scatterAx = ax[0,columnIdx].scatter(processedSample['processedTissuePositionList'][clusterIdx,0], processedSample['processedTissuePositionList'][clusterIdx,1], s=markerSize, linewidth=0)
        ax[0, 0].set_ylabel('Assigned cluster', rotation='horizontal', horizontalalignment='right', fontsize=5, fontweight='bold')
        for rowIdx, gene in enumerate(geneList):
            # clusterColorArray = np.array([clusterColor] * len(clusterIdx))
            geneIdx = processedSample['geneList'].index(gene)
            cellTypeMatrix = geneMatrixZScore[:, clusterIdx]
            cellTypeMatrix = cellTypeMatrix[geneIdx, :]
            cellTypeMatrixMeanZScore = np.squeeze(np.array(np.mean(cellTypeMatrix, axis=0)))
            meanZScore = np.mean(cellTypeMatrixMeanZScore)
            meanZScoreMatrix[rowIdx, columnIdx] = meanZScore
            # print(f"Mean z-score for cell type {j[1]} in cluster {sparseClusters[i]}: {meanZScore}")
            # ax[0, i].set_title(f'Cluster {i}')
            
            ax[0, columnIdx].set_title(clusterTitle, fontweight='bold')
            ax[rowIdx+1, 0].set_ylabel(gene, rotation='horizontal', horizontalalignment='right', fontweight='bold', style='italic')
            ax[rowIdx+1,columnIdx].imshow(processedSample['tissueImageProcessed'],cmap='gray_r')
            scatterAx = ax[rowIdx+1, columnIdx].scatter(processedSample['processedTissuePositionList'][clusterIdx,0], processedSample['processedTissuePositionList'][clusterIdx,1],c=cellTypeMatrixMeanZScore, cmap='Reds', s=markerSize, vmin=0, vmax=2, linewidth=0)
            ax[rowIdx+1,columnIdx].tick_params(
                axis='both',          # changes apply to the x-axis
                which='both',      # both major and minor ticks are affected
                bottom=False,      # ticks along the bottom edge are off
                top=False,         # ticks along the top edge are off
                labelbottom=False,
                left=False,
                labelleft=False)
        columnIdx += 1
    plt.suptitle(f'Mean z-score for regional marker gene in {processedSample["sampleID"]}', fontweight='bold')
    fig.text(0.5, 0.04, 'Assigned cluster', ha='center', fontweight='bold')
    fig.text(0.04, 0.5, 'Gene marker', va='center', rotation='vertical', fontweight='bold')
    cbar_ax = fig.add_axes([0.92, 0.13, 0.01, 0.6])
    fig.colorbar(scatterAx, cax=cbar_ax, fraction=0.01, pad=0.04)
    plt.show()
    if saveDir != None:
        plt.savefig(os.path.join(saveDir, f'regional_cluster_mean_z-score_for_region_marker_gene_{processedSample["sampleID"]}.pdf'), dpi=300)
        plt.close()    
    return meanZScoreMatrix
meanZScore = associateGenesWithClusters(processedSamples[0], clusterList, ['Wfs1', 'Foxp2', 'Prox1', 'Calb2'])
#%% run above function
layerGeneList = ['Foxp2']
for sampleIdx in range(len(processedSamples)):    
    clusterDF = stanly.performSpectralClustering(processedSamples[sampleIdx], k=12)
    associateGenesWithClusters(processedSamples[sampleIdx], clusterDF['cluster_labels'], layerGeneList)