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

# k is the number of clusters for the desired spectral clustering
k = 15
processedSamples = {}
for sampleIdx, subID in enumerate(participants['participant_id']):
    processedSamples[sampleIdx] = stanly.loadProcessedXeniumSample(os.path.join(rawdata, subID))
    # load clustering information and store in dictionary
    clusterDF = pd.read_csv(os.path.join(rawdata, subID, f'clusteringAndSilhouette_K{k}_{processedSamples[sampleIdx]["sampleID"]}_cluster_information.csv'))
    processedSamples[sampleIdx]['cluster_labels'] = clusterDF['cluster_labels']
    processedSamples[sampleIdx]['silhouette_values'] = clusterDF['silhouette_values']
    processedSamples[sampleIdx]['cluster_color'] = np.array([clusterDF['color_r'], clusterDF['color_g'], clusterDF['color_b']]).T
    # update to where you have your "{subjectID}_cluster_information.csv

origSample = stanly.loadProcessedXeniumSample(os.path.join(rawdata, 'sample-01'))
#%% create function to plot single sample information onto image from original sample
"""
Need to:
    1. select each sample one by one
    2. identify the barcodes for each cell in the sample and compare to the original
    3. select sufficient surrounding region of original to use as background image
    4. rotate image according to original rotation
    5. plot cropped coordinates/image with cluster based colors
"""
plt.close('all')
sampleIdx = 0
sampleForDisplay = processedSamples[sampleIdx]

#the barcode mask can be used to mask the coordinates
barcodeMask = [x in sampleForDisplay['barcodeList'] for x in origSample['barcodeList']]
xCentroid = np.mean(origSample['processedTissuePositionList'][barcodeMask, 0])
yCentroid = np.mean(origSample['processedTissuePositionList'][barcodeMask, 1])

fig, ax = plt.subplots()
ax.imshow(origSample['tissueImageProcessed'], cmap='gray_r')
ax.scatter(origSample['processedTissuePositionList'][barcodeMask, 0], origSample['processedTissuePositionList'][barcodeMask, 1], linewidth=0, s=2)
ax.scatter(xCentroid, yCentroid)

# set xlim and ylim based on values in coordinates
plt.xlim(xCentroid - 256, xCentroid + 256)
# reverse the order of the ylim because we're plotting an image in euclidean space
plt.ylim(yCentroid + 256, yCentroid - 256)
plt.show()

#%% now account for rotation
plt.close('all')
sampleIdx = 2
sampleForDisplay = processedSamples[sampleIdx]

#the barcode mask can be used to mask the coordinates
barcodeMask = [x in sampleForDisplay['barcodeList'] for x in origSample['barcodeList']]
rotatedCoordinates, rotatedImage, _ = stanly.rotateTissuePoints(origSample['processedTissuePositionList'], origSample['tissueImageProcessed'], experiment['rotation'][sampleIdx])

xCentroid = np.mean(rotatedCoordinates[barcodeMask, 0])
yCentroid = np.mean(rotatedCoordinates[barcodeMask, 1])
fig, ax = plt.subplots()
ax.imshow(rotatedImage, cmap='gray_r')
ax.scatter(rotatedCoordinates[barcodeMask, 0], rotatedCoordinates[barcodeMask, 1], c=sampleForDisplay['cluster_color'], linewidth=0, s=2)
ax.scatter(xCentroid, yCentroid)
plt.xlim(xCentroid - 256, xCentroid + 256)
# reverse the order of the ylim because we're plotting an image in euclidean space
plt.ylim(yCentroid + 256, yCentroid - 256)
plt.show()

#%% turn into function and run for all samples
plt.close('all')
def plotClustersOnOriginalImage(sampleForDisplay, degreesOfRotation, dataToPlot, colormap=None):
    # if dataToPlot == None:
    #     dataToPlot = sampleForDisplay['cluster_color']

    #the barcode mask can be used to mask the coordinates
    barcodeMask = [x in sampleForDisplay['barcodeList'] for x in origSample['barcodeList']]
    rotatedCoordinates, rotatedImage, _ = stanly.rotateTissuePoints(origSample['processedTissuePositionList'], origSample['tissueImageProcessed'], degreesOfRotation)
    
    xCentroid = np.mean(rotatedCoordinates[barcodeMask, 0])
    yCentroid = np.mean(rotatedCoordinates[barcodeMask, 1])
    fig, ax = plt.subplots()
    ax.imshow(rotatedImage, cmap='gray_r')
    ax.scatter(rotatedCoordinates[barcodeMask, 0], rotatedCoordinates[barcodeMask, 1], c=dataToPlot, cmap=colormap, linewidth=0, s=2)
    # ax.scatter(xCentroid, yCentroid)
    plt.xlim(xCentroid - 256, xCentroid + 256)
    # reverse the order of the ylim because we're plotting an image in euclidean space
    plt.ylim(yCentroid + 256, yCentroid - 256)
    plt.show()
    
for sampleIdx in range(len(processedSamples)):
    plotClustersOnOriginalImage(processedSamples[sampleIdx], experiment['rotation'][sampleIdx], processedSamples[sampleIdx]['cluster_color'])
    
#%% plot something besides clusters
plotClustersOnOriginalImage(processedSamples[0], experiment['rotation'][0], dataToPlot=np.squeeze(np.array(processedSamples[0]['geneMatrixLog2'][50, :].todense())), colormap='Reds')