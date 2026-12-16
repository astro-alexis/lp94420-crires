#!/usr/bin/python3
#
# Plots observed and ZDI model Stokes I profiles, then Stokes V profiles.
# Profiles are shifted vertically according to rotational phase

# File I/O definitions
#
def readLineModels(fileName):
    fModels = open(fileName)

    #Get the number of rotational phases, and the rotational cycle of each model
    nPhases = 0
    cycles = np.array([])
    for line in fModels:
        if (line.strip()!= ''):
            if (line.strip()[0] == '#'):
                nPhases += 1
                cycles = np.append(cycles, float(line.split()[-1]))
    fModels.seek(0)

    #Read in the set of ZDI model line profiles
    synWlSet = []
    synISet = []
    synVSet = []
    synWl = np.array([])
    synI = np.array([])
    synV = np.array([])
    flagGap = 0
    for line in fModels:
        if (line.strip() != ''): #use blank lines to separate sets
            if (line.strip()[0] != '#'):
                synWl = np.append(synWl, float(line.split()[0]))
                synI = np.append(synI, float(line.split()[1]))
                synV = np.append(synV, float(line.split()[2]))
                flagGap = 0
        else:
            #if we have just entered a blank line (or set of blank lines, 
            # save the old set and start an new set.
            if (flagGap == 0):
                synWlSet += [synWl]
                synISet += [synI]
                synVSet += [synV]
                synWl = np.array([])
                synI = np.array([])
                synV = np.array([])
            flagGap = 1
    fModels.close()

    return synWlSet, synISet, synVSet, cycles, nPhases
######################################################

def readLineObserved(fileName):
    #Read in the set of observed line profiles
    fObserved = open(fileName)
    
    obsWlSet = []
    obsISet = []
    obsIsigSet = []
    obsVSet = []
    obsVsigSet = []
    obsWl = np.array([])
    obsI = np.array([])
    obsIsig = np.array([])
    obsV = np.array([])
    obsVsig = np.array([])
    for line in fObserved:
        if (line.strip() != ''): #use blank lines to separate sets
            obsWl = np.append(obsWl, float(line.split()[0]))
            obsI = np.append(obsI, float(line.split()[1]))
            obsIsig = np.append(obsIsig, float(line.split()[2]))
            obsV = np.append(obsV, float(line.split()[3]))
            obsVsig = np.append(obsVsig, float(line.split()[4]))
        else:
            obsWlSet += [obsWl]
            obsISet += [obsI]
            obsIsigSet += [obsIsig]
            obsVSet += [obsV]
            obsVsigSet += [obsVsig]
            obsWl = np.array([])
            obsI = np.array([])
            obsIsig = np.array([])
            obsV = np.array([])
            obsVsig = np.array([])
    fObserved.close()

    return obsWlSet, obsISet, obsIsigSet, obsVSet, obsVsigSet
######################################################

#Main body

import numpy as np
import matplotlib.pyplot as plt
import matplotlib

#matplotlib.rcParams['ps.useafm'] = True
#matplotlib.rcParams['text.usetex'] = True
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype'] = 42

synWlSet, synISet, synVSet, cycles, nPhases = readLineModels('outLineModels.dat')

obsWlSet, obsISet, obsIsigSet, obsVSet, obsVsigSet = readLineObserved('outObserved.dat')

#Find profile vertical shifts, for stacking when plotting
maxObsI = 0.
minObsI = 1.
maxObsV = 0.
minObsV = 0.
meanRangeI = 0.0
for i in range (0, nPhases):
    if (obsISet[i].max() > maxObsI):
        maxObsI = obsISet[i].max()
    if (obsISet[i].min() < minObsI):
        minObsI = obsISet[i].min()
    if (obsVSet[i].max() > maxObsV):
        maxObsV = obsVSet[i].max()
    if (obsVSet[i].min() < minObsV):
        minObsV = obsVSet[i].min()
    meanRangeI += obsISet[i].max()-obsISet[i].min()
meanRangeI = meanRangeI/nPhases
rangeObsI = maxObsI-minObsI
rangeObsV = maxObsV-minObsV

#Sort profiles by phase for fixed vertical offset plotting
phases = np.array([cycles[i] - float(int(cycles[i])) for i in range(nPhases)])
phases[phases < 0] += 1.0
sortedIndices = np.argsort(phases)

#Fixed vertical offset per profile (instead of phase-based shift)
shiftVertI = rangeObsI * 0.8  # fixed offset between each Stokes I profile
shiftVertV = rangeObsV * 0.8  # fixed offset between each Stokes V profile

##Plot Stokes I profiles
#fig = plt.figure(figsize=(10., 10.))
#for i in range (0, nPhases):
#    phase = cycles[i]-float(int(cycles[i]))
#    if (phase < 0.): phase += 1.
#    obsIShift = obsISet[i] - shiftVertI*phase
#    synIShift = synISet[i] - shiftVertI*phase
#    contIShift = np.ones(len(synIShift)) - shiftVertI*phase
#    plt.plot(synWlSet[i], contIShift, 'b--') #continuum level
#    plt.errorbar(obsWlSet[i], obsIShift, yerr=obsIsigSet[i], fmt='k.')
#    plt.plot(synWlSet[i], synIShift, 'r-')
#    plt.text(synWlSet[i][-1], synIShift[-1], '{:6.3f}'.format(cycles[i]))
#plt.xlabel('Velocity (km/s)')
#plt.ylabel('I/Ic')
#plt.show()

#Plot Stokes I profiles
#version 2, for more reliable multicolumn plots
fig = plt.figure(figsize=(8., 10.))
maxColums=2

axList = []
for j in range(maxColums):
    phaseMin = 1.0/maxColums*j
    phaseMax = 1.0/maxColums*(j+1)
    ymax = -100.0
    ymin = 100.0

    ax = plt.subplot(1, maxColums, j+1)
    axList += [ax]

    #Get indices of profiles in this phase range, sorted by phase
    panelIndices = [idx for idx in sortedIndices if phases[idx] >= phaseMin and phases[idx] < phaseMax]

    for plotNum, i in enumerate(panelIndices):
        phase = phases[i]
        #Use fixed vertical offset based on position in sorted order
        obsIShift = obsISet[i] - shiftVertI*plotNum
        synIShift = synISet[i] - shiftVertI*plotNum
        contIShift = np.ones(len(synIShift)) - shiftVertI*plotNum
        textShift = (synWlSet[i][-1] - synWlSet[i][0])*0.06

        plt.plot(synWlSet[i], contIShift, 'b--') #continuum level
        plt.errorbar(obsWlSet[i], obsIShift, yerr=obsIsigSet[i], fmt='k.')
        plt.plot(synWlSet[i], synIShift, 'r-')
        plt.text(synWlSet[i][-1]+textShift, synIShift[-1], '{:6.3f}'.format(cycles[i]))
        ymax = max(ymax, obsIShift.max() + 2*obsIsigSet[i].max(),
                     synIShift.max() + 1*obsIsigSet[i].max(),
                     contIShift.max() + 1*obsIsigSet[i].max())
        ymin = min(ymin, obsIShift.min() - 2*obsIsigSet[i].max(),
                    synIShift.min() - 1*obsIsigSet[i].max())

    xmin, xmax = plt.xlim()
    #add a small margin for text labels etc.
    ymax = ymax + (ymax-ymin)*0.02
    ymin = ymin - (ymax-ymin)*0.01
    plt.ylim(ymin, ymax)
    # Add vertical dashed lines at velocity limits
    plt.axvline(xmin, color='gray', linestyle='--', linewidth=0.8)
    plt.axvline(xmax, color='gray', linestyle='--', linewidth=0.8)
    plt.xlim(xmin*1.1, xmax+4.*textShift)
    plt.xlabel('Velocity (km/s)')
    if (j == 0):
        plt.ylabel('I/Ic')

plt.tight_layout()
plt.savefig('fig-I.png', dpi=150)
plt.savefig('fig-I.pdf')
plt.show()


#Plot Stokes V profiles
#version 2, for more reliable multicolumn plots (same as Stokes I)
fig = plt.figure(figsize=(8., 10.))
maxColums=2

axListV = []
for j in range(maxColums):
    phaseMin = 1.0/maxColums*j
    phaseMax = 1.0/maxColums*(j+1)
    ymax = -100.0
    ymin = 100.0

    ax = plt.subplot(1, maxColums, j+1)
    axListV += [ax]

    #Get indices of profiles in this phase range, sorted by phase
    panelIndices = [idx for idx in sortedIndices if phases[idx] >= phaseMin and phases[idx] < phaseMax]

    for plotNum, i in enumerate(panelIndices):
        phase = phases[i]
        #Use fixed vertical offset based on position in sorted order
        obsVShift = obsVSet[i] - shiftVertV*plotNum
        synVShift = synVSet[i] - shiftVertV*plotNum
        contVShift = np.zeros(len(synVShift)) - shiftVertV*plotNum
        textShift = (synWlSet[i][-1] - synWlSet[i][0])*0.06

        plt.plot(synWlSet[i], contVShift, 'b--') #continuum level
        plt.errorbar(obsWlSet[i], obsVShift, yerr=obsVsigSet[i], fmt='k.')
        plt.plot(synWlSet[i], synVShift, 'r-')
        plt.text(synWlSet[i][-1]+textShift, synVShift[-1], '{:6.3f}'.format(cycles[i]))
        ymax = max(ymax, obsVShift.max() + 2*obsVsigSet[i].max(),
                     synVShift.max() + 1*obsVsigSet[i].max(),
                     contVShift.max() + 1*obsVsigSet[i].max())
        ymin = min(ymin, obsVShift.min() - 2*obsVsigSet[i].max(),
                    synVShift.min() - 1*obsVsigSet[i].max())

    xmin, xmax = plt.xlim()
    #add a small margin for text labels etc.
    ymax = ymax + (ymax-ymin)*0.02
    ymin = ymin - (ymax-ymin)*0.01
    plt.ylim(ymin, ymax)
    # Add vertical dashed lines at velocity limits
    plt.axvline(xmin, color='gray', linestyle='--', linewidth=0.8)
    plt.axvline(xmax, color='gray', linestyle='--', linewidth=0.8)
    plt.xlim(xmin*1.1, xmax+4.*textShift)
    plt.xlabel('Velocity (km/s)')
    if (j == 0):
        plt.ylabel('V/Ic')

plt.tight_layout()
plt.savefig('fig-V.png', dpi=150)
plt.savefig('fig-V.pdf')
plt.show()
