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
rawdata = os.path.join('/','media','zjpeters','Expansion', 'trainingST', 'rawdata')
derivatives = os.path.join('/','media','zjpeters','Expansion', 'trainingST', 'derivatives')
dataLoc = os.path.join('/','media','zjpeters','Expansion', 'trainingST', 'code', 'data')
stanlyLoc =  os.path.join('/','home','zjpeters','Documents','stanly','code')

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
#%%  recreate the figures above, but sorted based on cluster region ID

regionalClusters = ['CA1', 'CA2', 'CA3', 'DG', 'DG hilus']
regionalGenes = ['Slc17a7', 'Wfs1', 'Slit2', 'Prox1', 'Calb2']
# plt.close('all')
nsdN = 1
sdN = 1

def associateGenesWithClusters(processedSample, clusterIDs, geneList, markerSize=1, figureSize=None, saveDir=None):
    geneMatrixZScore = processedSample['geneMatrixLog2'].todense()
    geneMatrixZScore = (geneMatrixZScore - np.mean(geneMatrixZScore, axis=0))/np.std(geneMatrixZScore, axis=0)

    nOfClusters = len(np.unique(clusterIDs))
    # original figure size = (7.2,3.6)
    fig,ax = plt.subplots(len(geneList)+1, nOfClusters, figsize=figureSize)
    meanZScoreMatrix = np.zeros([len(geneList), nOfClusters])
    columnIdx = 0
    for clusterK in range(nOfClusters):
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
meanZScore = associateGenesWithClusters(processedSamples[0], clusterDF['cluster_labels'], ['Wfs1', 'Foxp2', 'Prox1', 'Calb2'])

#%% create dictionary of gene lists for cell type analysis

"""
identify genes present in allen data that are also present in:
    "Brain Cell Type Specific Gene Expression and Co-expression Network Architectures"
    https://www.nature.com/articles/s41598-018-27293-5
"""
minFoldChange = 3
# need to make this a more specific location
cellTypeSpreadsheetLocation = os.path.join(dataLoc,'cellTypeMarkerGeneInfo','Brain Cell Type Specific Gene Expression and Co-expression Network Architectures_41598_2018_27293_MOESM2_ESM_mouse_specificity.csv')
cellTypeGeneExpressionList = pd.read_csv(cellTypeSpreadsheetLocation)

cellTypeCasefoldList = []
for gene in cellTypeGeneExpressionList['gene']:
    cellTypeCasefoldList.append(gene.casefold())

sampleCasefoldList = []
for gene in processedSamples[0]['geneList']:
    sampleCasefoldList.append(gene.casefold())

cellTypeGeneIdx = [x in sampleCasefoldList for x in cellTypeCasefoldList]

cellTypeGenesInSample = cellTypeGeneExpressionList[cellTypeGeneIdx]
cellTypeGenesInSampleThr = cellTypeGenesInSample[cellTypeGenesInSample['grand_mean'] > minFoldChange]
# create lists of cell type genes
cellTypes = np.unique(cellTypeGenesInSampleThr['Celltype'])
cellTypeGeneLists = {}
for i in cellTypes:
    cellTypeDF = cellTypeGenesInSampleThr[cellTypeGenesInSampleThr['Celltype'] == i]
    singleCellTypeGeneList = []
    for j in cellTypeDF['gene']:
        try:
            geneIdx = sampleCasefoldList.index(j.casefold())
            singleCellTypeGeneList.append([processedSamples[0]['geneList'][geneIdx], geneIdx])
            cellTypeGeneLists[i] = np.array(singleCellTypeGeneList)

        except ValueError:
            # code above should work well, though might need to consider if there
            # are situations where a casefold gene name would lead to duplicates
            print('Gene not found')
# list of interneuron genes
for gene in ['Btbd11', 'Cntnap4', 'Eya4', 'Kcnmb2', 'Pvalb', 'Slit2', 'Col19a1', 'Kctd12', 'Necab1', 'Slc44a5', 'Sncg','Dner', 'Gad1', 'Gad2', 'Hapln1', 'Lamp5', 'Pde11a', 'Rasgrf2']:
    try:
        geneIdx = processedSamples[0]['geneList'].index(gene)
        singleCellTypeGeneList.append([gene, geneIdx])
        cellTypeGeneLists['interneurons'] = np.array(singleCellTypeGeneList)
    except ValueError:
        print('Gene not in list')

del(cellTypeGeneLists['neu'])
#%%
cellTypeNames = ['astrocytes', 'endothelial', 'microglia', 'oligodendrocytes', 'interneurons']

def associateGeneListsWithClusters(processedSample, clusterIDs, dictOfGeneLists, geneListNames=None, minFoldChange=3, markerSize=1, figureSize=None, saveDir=None):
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
    fig,ax = plt.subplots(len(dictOfGeneLists)+1, nOfClusters, figsize=figureSize)
    meanZScoreMatrix = np.zeros([len(dictOfGeneLists), nOfClusters])
    columnIdx = 0
    if geneListNames == None:
        geneListNames = list(dictOfGeneLists.keys())

    for clusterK in range(nOfClusters):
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
        for rowIdx, cellType in enumerate(cellTypeGeneLists): 
            geneMask = np.array(cellTypeGeneLists[cellType][:,1], dtype='int32')
            cellTypeMatrix = geneMatrixZScore[:, clusterIdx]
            cellTypeMatrix = cellTypeMatrix[geneMask, :]
            cellTypeMatrixMeanZScore = np.squeeze(np.array(np.mean(cellTypeMatrix, axis=0)))
            cellTypeMatrixMeanZScore[cellTypeMatrixMeanZScore < 0] = 0
            meanZScore = np.mean(cellTypeMatrixMeanZScore)
            meanZScoreMatrix[rowIdx, columnIdx] = meanZScore
            # geneIdx = processedSample['geneList'].index(gene)
            # cellTypeMatrix = geneMatrixZScore[:, clusterIdx]
            # cellTypeMatrix = cellTypeMatrix[geneIdx, :]
            # cellTypeMatrixMeanZScore = np.squeeze(np.array(np.mean(cellTypeMatrix, axis=0)))
            # meanZScore = np.mean(cellTypeMatrixMeanZScore)
            # meanZScoreMatrix[rowIdx, columnIdx] = meanZScore
            
            ax[0, columnIdx].set_title(clusterTitle, fontweight='bold')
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
        columnIdx += 1
    plt.suptitle(f'Mean z-score for gene lists in {processedSample["sampleID"]}', fontweight='bold')
    fig.text(0.5, 0.04, 'Assigned cluster', ha='center', fontweight='bold')
    fig.text(0.04, 0.5, 'Gene list', va='center', rotation='vertical', fontweight='bold')
    cbar_ax = fig.add_axes([0.92, 0.13, 0.01, 0.6])
    fig.colorbar(scatterAx, cax=cbar_ax, fraction=0.01, pad=0.04)
    plt.show()
    if saveDir != None:
        plt.savefig(os.path.join(saveDir, f'cell_type_cluster_mean_z-score_for_gene_lists_{processedSample["sampleID"]}.pdf'), dpi=300)
        plt.close()    
    return meanZScoreMatrix
x = associateGeneListsWithClusters(processedSamples[0], clusterDF['cluster_labels'], cellTypeGeneLists, cellTypeNames)