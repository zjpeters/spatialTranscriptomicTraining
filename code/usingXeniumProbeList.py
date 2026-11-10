#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Sep 23 16:24:52 2026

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
rawdata = os.path.join('/','media','zjpeters','Expansion', 'trainingST', 'rawdata')
derivatives = os.path.join('/','media','zjpeters','Expansion', 'trainingST', 'derivatives')
dataLoc = os.path.join('/','media','zjpeters','Expansion', 'trainingST', 'code', 'data')
stanlyLoc =  os.path.join('/','home','zjpeters','Documents','stanly','code')

xeniumProbeList = pd.read_csv(os.path.join('/','media','zjpeters','Expansion','sleepDepXeniumHippocampus','Xenium_mBrain_v1.1_metadata.csv'))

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
# for sampleIdx, subID in enumerate(participants['participant_id']):
#     processedSamples[sampleIdx] = stanly.loadProcessedXeniumSample(os.path.join(rawdata, subID))
    # update to where you have your "{subjectID}_cluster_information.csv
processedSamples[0] = stanly.loadProcessedXeniumSample(os.path.join(derivatives, 'YW-1_ROI_A1_hippocampus'))
clusterDF = pd.read_csv(os.path.join(derivatives, 'YW-1_ROI_A1_hippocampus', 'YW-1_ROI_A1_hippocampus_cluster_information.csv'))

#%% unique annotations
uniAnn = np.unique(xeniumProbeList['Annotation'])

xeniumProbeDict = dict.fromkeys(uniAnn)

for cellType in uniAnn:
    cellTypeDF = xeniumProbeList[xeniumProbeList['Annotation'] == cellType]
    cellTypeGeneList = []
    for gene in cellTypeDF['Genes']:
        cellTypeGeneList.append([gene, str(processedSamples[0]['geneList'].index(gene))])
    xeniumProbeDict[cellType] = np.array(cellTypeGeneList)
#%% import function
def associateGeneListsWithClusters(processedSample, clusterIDs, dictOfGeneLists, 
                                   mask=None, geneListNames=None, minFoldChange=3, 
                                   markerSize=1, figureSize=None, saveDir=None,
                                   maxClusterWidth=5, maxGeneListHeight=5):
    """
    SUMMARY.

    Parameters
    ----------
    processedSample : TYPE
        DESCRIPTION.
    clusterIDs : TYPE
        DESCRIPTION.
    dictOfGeneLists : TYPE
        DESCRIPTION.
    geneListNames : list, optional
        If given, will use these names for labeling the figure, otherwise will 
        use the key values from the dictionary. The default is None.
    minFoldChange : TYPE, optional
        DESCRIPTION. The default is 3.
    markerSize : TYPE, optional
        DESCRIPTION. The default is 1.
    figureSize : TYPE, optional
        DESCRIPTION. The default is None.
    saveDir : TYPE, optional
        DESCRIPTION. The default is None.

    Returns
    -------
    TYPE
        DESCRIPTION.
    """

    geneMatrixZScore = processedSample['geneMatrixLog2'].todense()
    geneMatrixZScore = (geneMatrixZScore - np.mean(geneMatrixZScore, axis=0))/np.std(geneMatrixZScore, axis=0)

    nOfClusters = len(np.unique(clusterIDs))
    # original figure size = (7.2,3.6)
    meanZScoreMatrix = np.zeros([len(dictOfGeneLists), nOfClusters])
    if geneListNames == None:
        geneListNames = list(dictOfGeneLists.keys())
    
    m = 0
    for clusterK in range(nOfClusters):
        if clusterK % maxClusterWidth == 0:
            m += 1
            columnIdx = 0
            fig,ax = plt.subplots(len(dictOfGeneLists)+1, maxClusterWidth, figsize=figureSize)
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
        for rowIdx, cellType in enumerate(dictOfGeneLists): 
            # if geneListIdx % maxGeneListHeight == 0:
            #     m += 1
            #     rowIdx = 0
            #     fig,ax = plt.subplots(len(dictOfGeneLists)+1, maxClusterWidth, figsize=figureSize)
            #     ax[0,columnIdx].tick_params(
            #         axis='both',          # changes apply to the x-axis
            #         which='both',      # both major and minor ticks are affected
            #         bottom=False,      # ticks along the bottom edge are off
            #         top=False,         # ticks along the top edge are off
            #         labelbottom=False,
            #         left=False,
            #         labelleft=False)
                
            #     clusterIdx = np.where(clusterIDs == clusterK)[0]
            #     ax[0,columnIdx].imshow(processedSample['tissueImageProcessed'],cmap='gray_r')
            #     scatterAx = ax[0,columnIdx].scatter(processedSample['processedTissuePositionList'][clusterIdx,0], processedSample['processedTissuePositionList'][clusterIdx,1], s=markerSize, linewidth=0)
            #     ax[0, 0].set_ylabel('Assigned cluster', rotation='horizontal', horizontalalignment='right', fontsize=5, fontweight='bold')
            geneMask = np.array(dictOfGeneLists[cellType][:,1], dtype='int32')
            cellTypeMatrix = geneMatrixZScore[:, clusterIdx]
            cellTypeMatrix = cellTypeMatrix[geneMask, :]
            cellTypeMatrixMeanZScore = np.squeeze(np.array(np.mean(cellTypeMatrix, axis=0)))
            cellTypeMatrixMeanZScore[cellTypeMatrixMeanZScore < 0] = 0
            meanZScore = np.mean(cellTypeMatrixMeanZScore)
            meanZScoreMatrix[rowIdx, columnIdx] = meanZScore
            
            ax[0, columnIdx].set_title(clusterTitle)
            ax[rowIdx+1, 0].set_ylabel(geneListNames[rowIdx], rotation='horizontal', horizontalalignment='right', fontweight='bold')
            # ax[rowIdx+1, 0].set_ylabel(gene, rotation='horizontal', horizontalalignment='right', fontweight='bold', style='italic')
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
            rowIdx += 1
        columnIdx += 1
    plt.suptitle(f'Mean z-score for gene lists in {processedSample["sampleID"]}, {m}', fontweight='bold')
    fig.text(0.5, 0.04, 'Assigned cluster', ha='center', fontweight='bold')
    fig.text(0.04, 0.5, 'Gene list', va='center', rotation='vertical', fontweight='bold')
    cbar_ax = fig.add_axes([0.92, 0.13, 0.01, 0.6])
    fig.colorbar(scatterAx, cax=cbar_ax, fraction=0.01, pad=0.04)
    plt.show()
    if saveDir != None:
        plt.savefig(os.path.join(saveDir, f'cell_type_cluster_mean_z-score_for_gene_lists_{processedSample["sampleID"]}_{m}.pdf'), dpi=300)
        plt.close()    
    return meanZScoreMatrix

x = associateGeneListsWithClusters(processedSamples[0], clusterDF['cluster_labels'], xeniumProbeDict, maxGeneListHeight=10)


#%% create sub-list

layerList = {}

layerList['L2 IT ENTl'] = xeniumProbeDict['L2 IT ENTl']
layerList['L2 IT ENTm'] = xeniumProbeDict['L2 IT ENTm']


x = associateGeneListsWithClusters(processedSamples[0], clusterDF['cluster_labels'], layerList, figureSize=(10,3))

#%% break above into two images

clusterSplit1Mask = np.empty(0, dtype='int32')
# loop over the clusters 0-6 (which means range ends at 7)
for i in range(7):
    clusterSplit1Mask = np.append(clusterSplit1Mask, np.where(clusterDF['cluster_labels'] == i)[0])

clusterDFSplit1 = clusterDF.loc[clusterSplit1Mask]

x = associateGeneListsWithClusters(processedSamples[0], clusterDF['cluster_labels'], layerList)

#%% create sub-list

layerList = {}

listOfL23Layers = ['L2 IT ENTl', 'L2 IT ENTm', 'L2/3 IT CTX', 'L2/3 IT ENTl', 'L2/3 IT RHP', 'L3 IT ENT']
layerList['L2/3 IT'] = np.empty([0,2])

for layerKey in listOfL23Layers:
    layerList['L2/3 IT'] = np.append(layerList['L2/3 IT'], xeniumProbeDict[layerKey], axis=0)

listOfL45Layers = ['L4 RSP-ACA', 'L4/5 IT CTX', 'L5 IT CTX', 'L5 NP CTX', 'L5 PPP', 'L5 PT CTX']
layerList['L4/5'] = np.empty([0,2])

for layerKey in listOfL45Layers:
    layerList['L4/5'] = np.append(layerList['L4/5'], xeniumProbeDict[layerKey], axis=0)


listOfL6Layers = ['L6 CT CTX', 'L6 IT ENTl', 'L6b CTX', 'L6b/CT ENT']
layerList['L6'] = np.empty([0,2])

for layerKey in listOfL6Layers:
    layerList['L6'] = np.append(layerList['L6'], xeniumProbeDict[layerKey], axis=0)



x = associateGeneListsWithClusters(processedSamples[0], clusterDF['cluster_labels'], layerList)

