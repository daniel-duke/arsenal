import arsenal as ars
import numpy as np
import math
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.ticker import MaxNLocator
from scipy.stats import linregress
from scipy.stats import gaussian_kde
from scipy.stats import norm
from scipy.stats import lognorm
from scipy.special import gammaln
from scipy.special import logsumexp
from scipy.interpolate import interp1d
from scipy.ndimage import gaussian_filter1d
import subprocess
import argparse
import shutil
import pickle
import os
import sys
import re
import ast

## Description
# Welcome! You have stumbled upon my humble arsenal of python functions for
  # analyzing simulations relevant to DNA origami, from oxDNA to DNAfold to
  # mesoscopic LAMMPS models. Enjoy!

## Terminology
# bais - 2D python array containing lists of base indices (starting from 0)
# bdis - 2D python array containing lists of bead indices (starting from 1)
# r - npoint x 3 numpy array containing positions
# points - nstep x npoint x 3 numpy array containing positions
# molecules - npoint-element numpy array containing the molecule index for each point (starting from 1)
# col2s - npoint-element numpy array containing atomDump second column data for each point
# dbox - float, periodic box diameter
# dbox3 - 3-element numpy array, periodic box diameter in each coordinate direction
# dbox3s - nstep x 3 numpy array, periodic box diameter in each coordinate direction at each time step


################################################################################
### Constants

NA = 6.022e23			# Avogadro's number
kB_kcal = 0.001987		# Boltzmann constant in kcal/mol
ox2nm = 0.8518			# oxDNA length to nm
nm2ox = 1/0.8518		# nm to oxDNA length
ox2kcal = 8.22			# oxDNA energy to kcal/mol
kcal2ox = 1/8.22		# kcal/mol to oxDNA energy


################################################################################
### Defaults

pdx = 0					# figure padding (x)
pdy = 0					# figure padding (y)
shx = 0					# box shift (x)
shy = 0					# box shift (y)
scx = 1					# box scale (x)
scy = 1					# box scale (y)


################################################################################
### File Readers

### read oxdna trajectory
def readOxDNA(datFile, nstep_skip=0, coarse_time=1, bais='all', coarse_points=1, nstep_max='all', **kwargs):

	### additional keyword args
	checkBackbone 		= False 	if 'checkBackbone' not in kwargs else kwargs['checkBackbone']
	ntFirstStrand 		= 'auto'	if 'ntFirstStrand' not in kwargs else kwargs['ntFirstStrand']
	useHbondSite 		= False		if 'useHbondSite' not in kwargs else kwargs['useHbondSite']
	useHelixCenter 		= False		if 'useHelixCenter' not in kwargs else kwargs['useHelixCenter']
	ignorePBC 			= False		if 'ignorePBC' not in kwargs else kwargs['ignorePBC']
	getAxes				= False		if 'getAxes' not in kwargs else kwargs['getAxes']
	getDbox3 			= False		if 'getDbox3' not in kwargs else kwargs['getDbox3']
	getStepsPerFrame	= False		if 'getStepsPerFrame' not in kwargs else kwargs['getStepsPerFrame']
	keepOxUnits			= False		if 'keepOxUnits' not in kwargs else kwargs['keepOxUnits']
	hush				= False		if 'hush' not in kwargs else kwargs['hush']

	### notes
	# assumes the bais array stores the base indices starting from 0.
	# assumes the the dump frequency does not change, which it never should.
	# assumes the box diameter does not change, which it never should.
	# unless instructed otherwise, returns only first dimension of box diameter.
	# all three dimensions of the box are used to get the points.
	# backbone bond checking assumes the first ntFirstStrand nucleotides form a continous strand.
	# backbond bond checking assumes all bases form one continuous strand if ntFirstStrand is set to auto.
	# backbone bond checking defaults to max separation of ~ 0.7564 + 0.25 (r_0_backbone + Delta_FENE for oxDNA2).
	
	### look for file
	if not hush: print("Reading oxDNA trajectory...")
	ars.checkFileExist(datFile, "trajectory")

	### count lines
	with open(datFile, 'rb') as f:
		nline = sum(1 for _ in f)

	### extract metadata
	with open(datFile, 'r') as f:

		### read header
		header = []
		for i in range(3):
			header.append(f.readline())

		### check if first line looks like an oxDNA trajectory
		if header[0][:4] != "t = ":
			print("Error: First line of trajectory file doesn't match expected (oxDNA) format.\n")
			sys.exit(1)

		### parse first header
		step_init = int(header[0].split()[2])
		dbox3 = np.array(header[1].split()[2:5],dtype=float)

		### look for next frame
		steps_per_frame = 0
		for nba_total,line in enumerate(f,start=1):
			if line[0] == 't':
				steps_per_frame = int(line.split()[2]) - step_init
				nba_total -= 1
				break

	### count steps
	nstep_recorded = nline // (nba_total+3)
	nstep_trimmed = (nstep_recorded-nstep_skip) // coarse_time
	if nstep_trimmed <= 0:
		print("Error: Cannot read oxDNA trajectory - too much initial time cut off.\n")
		sys.exit(1)

	### determine number of steps to use
	if isinstance(nstep_max, str) and nstep_max == 'all':
		nstep_use = nstep_trimmed
	elif ars.isinteger(nstep_max):
		nstep_use = min([nstep_max,nstep_trimmed])
	else:
		print("Error: Cannot read oxDNA trajectory - max number of steps must be 'all' or integer.\n")
		sys.exit(1)

	### report step counts
	if not hush: 
		print("{:1.2e} steps in simulation".format(nstep_recorded*steps_per_frame))
		print("{:1.2e} steps in trajectory".format(nstep_recorded))
		print("{:1.2e} steps for analysis".format(nstep_use))

	### determine bases to use
	getGroups = False
	if isinstance(bais, str) and bais == 'all':
		bais = [range(int(np.ceil(nba_total/coarse_points)))]
	elif ars.isinteger(bais):
		bais = [range(int(np.ceil(bais/coarse_points)))]
	elif ars.isarray(bais) and ars.isinteger(bais[0]):
		bais = [bais[::coarse_points]]
	elif ars.isarray(bais) and ars.isarray(bais[0]) and ars.isinteger(bais[0][0]):
		getGroups = True
		bais = [bais[i][::coarse_points] for i in range(len(bais))]
	else:
		print("Error: Cannot read oxDNA trajectory - base indices must be 'all', integer, 1D int array, or 2D int array.\n")
		sys.exit(1)

	### prepare for backbone bond checking
	if checkBackbone:
		r12_eq_max = 1
		stretched_count = 0
		if isinstance(ntFirstStrand, str) and ntFirstStrand == 'auto':
			ntFirstStrand = nba_total
		elif not ars.isinteger(ntFirstStrand):
			print("Error: Cannot read oxDNA trajectory - number of nucleotides in first strand must be 'auto' or integer.\n")
			sys.exit(1)

	### count total number of bases to use
	nba_use = 0
	for i in range(len(bais)):
		nba_use += len(bais[i])

	### initialize
	points = np.zeros((nstep_use,nba_use,3))
	if getGroups: groups = np.zeros(nba_use, dtype=int)
	if getAxes: axes = np.zeros((nstep_use,nba_use,3,3))

	### extract the data
	if not hush: ars.initStatusBar("Reading file")
	with open(datFile, 'r') as f:

		### loop over steps
		si = 0
		for i in range(nstep_recorded):

			### read frame
			content = [f.readline() for _ in range(nba_total+3)]

			### skip unused steps
			if i < nstep_skip or (i+1-nstep_skip)%coarse_time != 0:
				continue

			### loop over points
			pi = 0
			for g in range(len(bais)):
				for j in range(len(bais[g])):
					bai = bais[g][j]

					### read line if valid
					if bai < nba_total:
						line = content[3+bai].split()
					else:
						print(f"Error: Cannot read oxDNA trajectory - requested base index {bai} exceeds the number of bases in the simulation ({nba_total}).\n")
						sys.exit(1)

					### set group
					if getGroups and si == 0:
						groups[pi] = g + 1

					### read values
					com = np.array(line[:3], dtype=float)
					if useHbondSite or useHelixCenter or getAxes:
						a1 = np.array(line[3:6], dtype=float)
					if getAxes:
						a3 = np.array(line[6:9], dtype=float)
						a2 = np.cross(a3,a1)

					### store values
					if useHbondSite:
						points[si,pi] = com + 0.4*a1
					elif useHelixCenter:
						points[si,pi] = com + 0.6*a1
					else:
						points[si,pi] = com
					if getAxes:
						axes[si,pi] = [a1,a2,a3]

					### increment
					pi += 1

			### periodic boundary
			if not ignorePBC:
				points[si] = ars.applyPBC( points[si], dbox3 )

			### check backbone bond lengths
			if checkBackbone:
				for bai in range(ntFirstStrand-1):
					line0 = content[3+bai+0].split()
					line1 = content[3+bai+1].split()
					com_bai0 = np.array(line0[:3], dtype=float)
					com_bai1 = np.array(line1[:3], dtype=float)
					a1_bai0  = np.array(line0[3:6], dtype=float)
					a1_bai1  = np.array(line1[3:6], dtype=float)
					a3_bai0  = np.array(line0[6:9], dtype=float)
					a3_bai1  = np.array(line1[6:9], dtype=float)
					a2_bai0 = np.cross(a3_bai0, a1_bai0)
					a2_bai1 = np.cross(a3_bai1, a1_bai1)
					bb_bai0 = com_bai0 - 0.34*a1_bai0 + 0.3408*a2_bai0
					bb_bai1 = com_bai1 - 0.34*a1_bai1 + 0.3408*a2_bai1
					r12_eq  = np.linalg.norm(bb_bai1-bb_bai0)
					if r12_eq > r12_eq_max:
						stretched_count += 1

			### updates
			if not hush: ars.updateStatusBar(si,nstep_use)

			### finish or increment
			if si+1 == nstep_use:
				break
			else:
				si += 1

	### stretched backbone warning
	if checkBackbone and stretched_count > 0:
		print(f"Flag: Backbone bond exceeded max value {stretched_count} times.")

	### oxDNA units to nm
	if not keepOxUnits:
		points *= ars.ox2nm
		dbox3 *= ars.ox2nm

	### result
	output = [ points, dbox3[0] ]
	if getDbox3: output[-1] = dbox3
	if getGroups: output.append(groups)
	if getAxes: output.append(axes)
	if getStepsPerFrame: output.append(steps_per_frame*coarse_time)
	return output


### read oxdna trajectory
def getNstepOx(datFile, nstep_skip=0, coarse_time=1, hush=False):

	### count number of lines
	ars.checkFileExist(datFile, "trajectory")
	with open(datFile, 'rb') as f:
		nline = sum(1 for _ in f)

	### extract metadata
	with open(datFile, 'r') as f:

		### read header
		header = []
		for i in range(3):
			header.append(f.readline())

		### check if first line looks like an oxDNA trajectory
		if header[0][:4] != "t = ":
			print("Error: First line of trajectory file doesn't match expected (oxDNA) format.\n")
			sys.exit(1)

		### parse first header
		step_init = int(header[0].split()[2])
		dbox3 = np.array(header[1].split()[2:5], dtype=float)

		### look for next frame
		steps_per_frame = 0
		for nba_total,line in enumerate(f,start=1):
			if line[0] == 't':
				steps_per_frame = int(line.split()[2]) - step_init
				nba_total -= 1
				break

	### count steps
	nstep_recorded = nline // (nba_total+3)
	nstep_trimmed = (nstep_recorded-nstep_skip) // coarse_time
	if nstep_trimmed <= 0:
		print("Error: Cannot read oxDNA trajectory - too much initial time cut off.\n")
		sys.exit(1)

	### report step counts
	if not hush:
		print("{:1.2e} steps in simulation".format(nstep_recorded*steps_per_frame))
		print("{:1.2e} steps in trajectory".format(nstep_recorded))
		print("{:1.2e} steps for analysis".format(nstep_trimmed))

	### result
	return nstep_trimmed


### read lammps-style trajectory
def readAtomDump(datFile, nstep_skip=0, coarse_time=1, bdis='all', coarse_points=1, nstep_max='all', **kwargs):
	
	### additional keyword args
	ignorePBC			= False		if 'ignorePBC' not in kwargs else kwargs['ignorePBC']
	getDbox3s			= False		if 'getDbox3s' not in kwargs else kwargs['getDbox3s']
	getQuats			= False		if 'getQuats' not in kwargs else kwargs['getQuats']
	extra_colIDs		= None		if 'extra_colIDs' not in kwargs else kwargs['extra_colIDs']
	staticExtra			= False		if 'staticExtra' not in kwargs else kwargs['staticExtra']
	getStepsPerFrame	= False		if 'getStepsPerFrame' not in kwargs else kwargs['getStepsPerFrame']
	hush				= False		if 'hush' not in kwargs else kwargs['hush']

	### notes
	# assumes the bdis array stores the atom indices starting from 1.
	# assumes the dump frequency never changes, which it never should.
	# unless instructed otherwise, returns only first dimension of box diameter in first timestep.
	# all three dimensions of the box are extracted each timestep and used to get the points.

	### check for file
	if not hush: print("Reading LAMMPS-style trajectory...")
	ars.checkFileExist(datFile, "trajectory")

	### interpret input
	getExtra = False
	if extra_colIDs is not None:
		getExtra = True
		if not ars.isarray(extra_colIDs):
			extra_colIDs = [extra_colIDs]
		nextra = len(extra_colIDs)

	### count lines
	with open(datFile, 'rb') as f:
		nline = sum(1 for _ in f)

	### extract metadata from header
	with open(datFile, 'r') as f:

		### read header
		header = []
		for i in range(9):
			header.append(f.readline())

		### check if first line looks like a LAMMPS trajectory
		if header[0][:14] != "ITEM: TIMESTEP":
			print("Error: First line of trajectory file doesn't match expected (LAMMPS) format.\n")
			sys.exit(1)

		### parse header
		step_init = int(header[1].split()[0])
		nbd_total = int(header[3].split()[0])

		### initialize columns
		col_x = None
		col_quat = None
		if getExtra:
			cols_extra = nextra*[None]
			for i,colID in enumerate(extra_colIDs):
				if ars.isnumber(colID):
					cols_extra[i] = int(colID)-1

		### parse columns
		line = header[8].split()
		for i in range(2,len(line)):
			if line[i] == 'xs':
				isScaled = True
				col_x = i-2
			elif line[i] == 'x':
				isScaled = False
				col_x = i-2
			elif line[i] == 'c_quat[1]':
				col_quat = i-2
			elif getExtra:
				for j,colID in enumerate(extra_colIDs):
					if not ars.isnumber(colID) and line[i] == colID:
						cols_extra[j] = i-2

		if col_x is None:
			print("Error: No position column found.\n")
			sys.exit(1)
		if getQuats and col_quat is None:
			print("Error: No quaternion column found.\n")
			sys.exit(1)
		if getExtra:
			if any(c is None for c in cols_extra):
				print("Error: Could not find one or more extra item columns.\n")
				sys.exit(1)

		### look for next frame
		steps_per_frame = 0
		for i in range(nbd_total+2):
			line = f.readline()
		if line: steps_per_frame = int(line.split()[0]) - step_init

	### count steps
	nstep_recorded = nline // (nbd_total+9)
	nstep_trimmed = (nstep_recorded-nstep_skip-1) // coarse_time + 1
	if nstep_trimmed <= 0:
		print("Error: Cannot read atom dump - too much initial time cut off.\n")
		sys.exit(1)

	### interpret input
	if isinstance(nstep_max, str) and nstep_max == 'all':
		nstep_use = nstep_trimmed
	elif ars.isinteger(nstep_max):
		nstep_use = min([nstep_max,nstep_trimmed])
	else:
		print("Error: Cannot read atom dump - max number of steps must be 'all' or integer.\n")
		sys.exit(1)

	### report step counts
	if not hush:
		print("{:1.2e} steps in simulation".format((nstep_recorded-1)*steps_per_frame))
		print("{:1.2e} steps in trajectory".format(nstep_recorded))
		print("{:1.2e} steps for analysis".format(nstep_use))

	### interpret input
	getGroups = False
	if isinstance(bdis, str) and bdis == 'all':
		bdis = [list(range(1,int(np.ceil(nbd_total/coarse_points))+1))]
	elif ars.isinteger(bdis):
		bdis = [list(range(1,int(np.ceil(bdis/coarse_points))+1))]
	elif ars.isarray(bdis) and ars.isinteger(bdis[0]):
		bdis = [bdis[::coarse_points]]
	elif ars.isarray(bdis) and ars.isarray(bdis[0]) and ars.isinteger(bdis[0][0]):
		getGroups = True
		bdis = [bdis[i][::coarse_points] for i in range(len(bdis))]
	else:
		print("Error: Cannot read atom dump - bead indices must be 'all', integer, 1D int array, or 2D int array.\n")
		sys.exit(1)

	### count total number of beads to use
	nbd_use = 0
	for i in range(len(bdis)):
		nbd_use += len(bdis[i])

	### initialize
	points = np.zeros((nstep_use,nbd_use,3))
	dbox3s = np.zeros((nstep_use,3))
	if getGroups: groups = np.zeros(nbd_use, dtype=int)
	if getQuats: quats = np.zeros((nstep_use,nbd_use,4))
	if getExtra: extras = np.zeros((nstep_use,nbd_use,nextra))
	if staticExtra: extras = extras[0]

	### extract the data
	ars.initStatusBar("Reading file")
	with open(datFile, 'r') as f:

		### loop over steps
		si = 0
		for i in range(nstep_recorded):

			### read frame
			content = [f.readline() for _ in range(nbd_total+9)]

			### skip unused steps
			if i < nstep_skip or (i-nstep_skip)%coarse_time != 0:
				continue

			for k in range(3):
				line = content[5+k].split()
				dbox3s[si,k] = float(line[1]) - float(line[0])

			### loop over points
			pi = 0
			for g in range(len(bdis)):
				for j in range(len(bdis[g])):
					bdi = bdis[g][j]

					### read line if valid
					if bdi <= nbd_total:
						line = content[9+bdi-1].split()
					else:
						print(f"Error: Cannot read atom dump - requested bead index {bdi} exceeds the number of beads in the simulation ({nbd_total}).\n")
						sys.exit(1)

					### read descriptors
					if si == 0:
						if getGroups:
							groups[pi] = g + 1
						if staticExtra:
							for k in range(nextra):
								extras[pi,k] = line[cols_extra[k]]

					### read positions
					points[si,pi] = np.array(line[col_x:col_x+3], dtype=float)
					if isScaled:
						points[si,pi] = (points[si,pi]-1/2)*dbox3s[si]

					### read orientations
					if getQuats:
						quats[si,pi] = np.array(line[col_quat:col_quat+4], dtype=float)

					### read extra data
					if getExtra and not staticExtra:
						for k in range(nextra):
							extras[si,pi,k] = line[cols_extra[k]]

					### increment
					pi += 1

			### periodic boundary
			if not ignorePBC:
				points[si] = ars.applyPBC(points[si], dbox3s[si])

			### progress updates
			ars.updateStatusBar(si,nstep_use)

			### finish or increment
			if si+1 == nstep_use:
				break
			else:
				si += 1

	### remove useless dimension
	if getExtra and nextra == 1:
		extras = np.squeeze(extras,axis=-1)

	### results
	output = [ points, dbox3s[0,0] ]
	if getDbox3s: output[-1] = dbox3s
	if getGroups: output.append(groups)
	if getQuats: output.append(quats)
	if getExtra: output.append(extras)
	if getStepsPerFrame: output.append(steps_per_frame*coarse_time)
	return output


### extract number of steps from lammps-style trajectory
def getNstep(datFile, nstep_skip=0, coarse_time=1):
	ars.checkFileExist(datFile, "trajectory")
	with open(datFile, 'r') as f:
		for i, line in enumerate(f):
			if i == 3:
				nbd_total = int(line.split()[0])
				break
		nlines = i + 1 + sum(1 for _ in f)
	nstep_recorded = nlines // (nbd_total + 9)
	nstep_trimmed = (nstep_recorded-nstep_skip-1) // coarse_time + 1
	if nstep_trimmed <= 0:
		print("Error: Cannot get number of steps in atom dump - too much initial time cut off.\n")
		sys.exit(1)
	return nstep_trimmed


### extract effective steps per frame from lammps-style trajectory
def getStepsPerFrame(datFile, coarse_time=1):
	ars.checkFileExist(datFile, "trajectory")
	steps_per_frame = 0
	with open(datFile, 'r') as f:
		for i, line in enumerate(f):
			if i == 1:
				step_init = int(line.split()[0])
			if i == 3:
				nbd_total = int(line.split()[0])
			if i > 3 and i == nbd_total + 10:
				steps_per_frame = int(line.split()[0]) - step_init
				break
	return steps_per_frame * coarse_time


### read the given columns from a dump file
def readDump(dumpFile, nstep_skip=0, coarse_time=1, cols='all', nstep_max='all', **kwargs):

	### additional keyword arguments
	isInt	= False	if 'isInt' not in kwargs else kwargs['isInt']
	hush	= False	if 'hush' not in kwargs else kwargs['hush']

	### find dump file
	if not hush: print("Parsing LAMMPS-style dump...")
	ars.checkFileExist(dumpFile, "dump")

	### get metadata
	with open(dumpFile, 'r') as f:
		content = iter(f)
		for line in range(9):
			next(content)
		ncol_dump = len(next(content).split())

	### interpret input
	if cols == 'all':
		cols = np.arange(ncol_dump,dtype=int)
	elif ars.isinteger(cols) and cols < ncol_dump:
		cols = np.asarray([cols])
	elif ars.isarray(cols) and ars.isinteger(cols[0]) and max(cols) < ncol_dump:
		cols = np.asarray(cols)
	else:
		print("Error: Cannot read dump - columns must be 'all', integer, or 1D integer array.\n")
		sys.exit(1)
	if isinstance(nstep_max, str) and nstep_max == 'all':
		nstep_max = 0
	elif not ars.isinteger(nstep_max):
		print("Error: Cannot read dump - max number of steps must be 'all' or integer.\n")
		sys.exit(1)

	### count columns
	ncol = len(cols)

	### count steps
	with open(dumpFile, 'rb') as f:
		nstep_recorded = sum(1 for line in f if line.startswith(b'ITEM: TIMESTEP'))
	nstep_use = max(0, (nstep_recorded-nstep_skip-1)//coarse_time + 1)
	if nstep_max:
		nstep_use = min(nstep_use, nstep_max)

	### initialize
	data = []
	step_count = 0

	### loop over lines
	if not hush: ars.initStatusBar("Reading file")
	with open(dumpFile, 'r') as f:
		content = iter(f)
		for line in content:

			### do nothing with first line and skip next 2 lines
			for line in range(2): next(content)

			### count entries for this step
			nentry = int(next(content))

			### skip next 5 lines
			for line in range(5): next(content)

			### determine if skipping step
			if step_count < nstep_skip or (step_count-nstep_skip)%coarse_time != 0:
				for line in range(nentry):
					next(content)

			### if reading step
			else:

				### initialize step data
				dtype = int if isInt else float
				data_step = np.zeros((nentry,ncol), dtype=dtype)

				### read data
				for i in range(nentry):
					line = next(content).split()
					data_step[i] = [line[c] for c in cols]

				### save step data
				data.append(data_step)

				### progress updates
				if not hush: ars.updateStatusBar(len(data)-1,nstep_use)

				### stop collecting data
				if len(data) == nstep_max:
					break

			### increase step count
			step_count = step_count + 1

	### result
	return data


### extract and plot thermo data from lammps output
def plotThermo(reportFile="report.out", cols=["E_mol","TotEng"]):

	### load report file
	ars.checkFileExist(reportFile, "report")
	with open(reportFile, 'r') as f:
		content = f.readlines()

	### find thermo headers
	idx_headers = [i for i, line in enumerate(content) if re.match(r'^\s*Step', line)]
	if not idx_headers:
		print("Error: Could not read thermo file - no thermo header (\"Step...\") found.")
	idx_header = idx_headers[-1]
	header = content[idx_header].split()

	### read the data
	data = []
	for line in content[idx_header+1:]:
		vals = line.split()
		if len(vals) != len(header) or not ars.isnumber(vals[0]):
			break
		vals = list(map(float,vals))
		data.append(vals)

	### process data
	if not data:
		print("Error: Could not read thermo file - no data found after header.\n")
		sys.exit(1)
	data = np.asarray(data)
	data_dict = {col: data[:,i] for i,col in enumerate(header)}
	for col in cols:
		if col not in data_dict:
			print(f"Warning: '{col}' not found in thermo columns, skipping.")
			continue

	### plot all data
	for col in cols:
		ars.plotLine(data_dict["Step"], data_dict[col], figLabel="Thermo", label=col)
	plt.xlabel("Time Step")
	plt.legend()

	### plot distributions
	for col in cols:
		ars.plotHist(data_dict[col], Alabel=col, figLabel=col, plotAvgLine=True, plotMedLine=True)


### read lammps-style geometry
def readGeo(geoFile, **kwargs):

	### keyword arguments
	style		= 'mol'	if 'style' not in kwargs else kwargs['style']
	extraLabel	= None	if 'extraLabel' not in kwargs else kwargs['extraLabel']
	getDbox3	= False	if 'getDbox3' not in kwargs else kwargs['getDbox3']
	getCharges	= False	if 'getCharges' not in kwargs else kwargs['getCharges']
	getBonds	= False if 'getBonds' not in kwargs else kwargs['getBonds']
	getAngles	= False if 'getAngles' not in kwargs else kwargs['getAngles']

	### notes
	# all indices are stored directly as they appear in the geometry file; in
	  # other words, the molecule indices, type indices, and atom indices in 
	  # the bonds all start from 1.

	### load geometry file
	ars.checkFileExist(geoFile, "geometry")
	with open(geoFile, 'r') as f:
		content = f.readlines()

	### get atom and bond counts
	natom = -1
	nbond = -1
	nangle = -1
	nellipsoid = -1
	for i in range(len(content)):
		if len(content[i].split()) == 2:
			if content[i].split()[1] == 'atoms':
				natom = int(content[i].split()[0])
			if content[i].split()[1] == 'bonds':
				nbond = int(content[i].split()[0])
			if content[i].split()[1] == 'angles':
				nangle = int(content[i].split()[0])
			if content[i].split()[1] == 'ellipsoids':
				nellipsoid = int(content[i].split()[0])
		if natom != -1 and nbond != -1 and nangle != -1 and (style != 'ox' or nellipsoid != -1):
			break
		if i == len(content)-1:
			if natom == -1:
				natom = 0
			if nbond == -1:
				nbond = 0
			if nangle == -1:
				nangle = 0
			if nellipsoid == -1:
				nellipsoid = 0

	### check ellipsoid count
	if style == 'ox' and nellipsoid != natom:
		print("Error: Number of ellipsoids (" + str(nellipsoid) + ") does not match number of atoms (" + str(natom) + ").\n")
		sys.exit(1)

	### get box diameter
	dbox3 = np.zeros(3)
	for i in range(len(content)):
		line = content[i].split()
		if len(line) == 4 and line[2] == 'xlo':
			dbox3[0] = float(line[1]) - float(line[0])
		if len(line) == 4 and line[2] == 'ylo':
			dbox3[1] = float(line[1]) - float(line[0])
		if len(line) == 4 and line[2] == 'zlo':
			dbox3[2] = float(line[1]) - float(line[0])
		if all(dbox3>0):
			break

	### initialize
	r = np.zeros((natom,3))
	ids = np.zeros(natom, dtype=int)
	molecules = np.zeros(natom, dtype=int)
	types = np.zeros(natom, dtype=int)
	if getCharges: charges = np.zeros(natom)
	if getBonds: bonds = np.zeros((nbond,3), dtype=int)
	if getAngles: angles = np.zeros((nangle,4), dtype=int)

	### get atom information
	if natom:
		for i in range(len(content)):
			if len(content[i].split()) > 0 and content[i].split()[0] == 'Atoms':
				line_idx = i+2
				break	
		for i in range(natom):
			line = content[line_idx].split()
			line_idx += 1

			### identification
			ai = int(line[0])-1

			### gather data for molecular atom style
			if style == 'mol':
				if len(line) != 6 and len(line) != 9:
					print("Error: Incorrect number of columns for atom style molecular.\n")
					sys.exit(1)
				molecules[ai] = line[1]
				types[ai] = line[2]
				r[ai] = line[3:6]

			### gather data for full atom style
			elif style == 'full':
				if len(line) != 7 and len(line) != 10:
					print("Error: Incorrect number of columns of atom style full.\n")
					sys.exit(1)
				molecules[ai] = line[1]
				types[ai] = line[2]
				r[ai] = line[4:7]
				if getCharges:
					charges[ai] = line[3]

			### gather data for ox atom style
			elif style == 'ox':
				if len(line) != 8 and len(line) != 11:
					print("Error: Incorrect number of columns of atom style oxDNA.\n")
					sys.exit(1)
				types[ai] = line[1]
				r[ai] = line[2:5]
				molecules[ai] = line[5]

			### throw error
			else:
				print("Error: Cannot read geometry - unrecognized atom style.\n")
				sys.exit(1)

	### get bond information
	if getBonds and nbond:
		for i in range(len(content)):
			if len(content[i].split()) > 0 and content[i].split()[0] == 'Bonds':
				line_idx = i+2
				break
		for i in range(nbond):
			line = content[line_idx].split()
			bonds[i,0] = line[1]
			bonds[i,1] = line[2]
			bonds[i,2] = line[3]
			line_idx += 1

	### get angle information
	if getAngles and nangle:
		for i in range(len(content)):
			if len(content[i].split()) > 0 and content[i].split()[0] == 'Angles':
				line_idx = i+2
				break
		for i in range(nangle):
			line = content[line_idx].split()
			angles[i,0] = line[1]
			angles[i,1] = line[2]
			angles[i,2] = line[3]
			angles[i,3] = line[4]
			line_idx += 1

	### get bond information
	if extraLabel is not None:
		line_idx = -1
		for i in range(len(content)):
			if len(content[i].split()) > 0 and content[i].split()[0] == extraLabel:
				line_idx = i+2
				break

		### check if extras were found
		if line_idx == -1:
			print("Error: extra label not found.\n")
			sys.exit(1)

		nextra = len(content[line_idx].split())-1
		extras = np.zeros((natom,nextra))
		for i in range(natom):
			line = content[line_idx].split()
			line_idx += 1

			ai = int(line[0])-1
			for j in range(nextra):
				extras[ai,j] = line[j+1]

	### get ellipsoid information
	if style == 'ox':
		radii = np.zeros((natom,3))
		quats = np.zeros((natom,4))
		for i in range(len(content)):
			if len(content[i].split()) > 0 and content[i].split()[0] == 'Ellipsoids':
				line_idx = i+2
				break
		for i in range(natom):
			line = content[line_idx].split()
			ai = int(line[0])-1
			radii[ai,0] = float(line[1])/2
			radii[ai,1] = float(line[2])/2
			radii[ai,2] = float(line[3])/2
			quats[ai,0] = line[4]
			quats[ai,1] = line[5]
			quats[ai,2] = line[6]
			quats[ai,3] = line[7]
			line_idx += 1

	### results
	output = [ r, dbox3[0] ]
	if getDbox3: output[-1] = dbox3
	output.append(molecules)
	output.append(types)
	if getCharges: output.append(charges)
	if style == 'ox': output.append(radii)
	if style == 'ox': output.append(quats)
	if getBonds: output.append(bonds)
	if getAngles: output.append(angles)
	if extraLabel is not None: output.append(extras)
	return output


### read wham output
def readWham(whamFile, nbin):
	ars.checkFileExist(whamFile, "wham")
	with open(whamFile, 'r') as f:
		content = f.readlines()
	content = ars.cleanFileContent(content)
	op = np.zeros(nbin)
	PMF = np.zeros(nbin)
	PMF_err = np.zeros(nbin)
	for i in range(nbin):
		op[i] = content[i].split()[0]
		PMF[i] = content[i].split()[1]
		PMF_err[i] = content[i].split()[2]
	return op, PMF, PMF_err


### read wham-2d output
def readWham2D(whamFile, nbin):
	ars.checkFileExist(whamFile, "wham")
	with open(whamFile, 'r') as f:
		content = f.readlines()
	content = ars.cleanFileContent(content)
	op1 = np.zeros((nbin[1],nbin[0]))
	op2 = np.zeros((nbin[1],nbin[0]))
	PMF = np.zeros((nbin[1],nbin[0]))
	for i in range(nbin[0]):
		for j in range(nbin[1]):
			line = content[i*nbin[1]+j].split()
			op1[j,i] = line[0]
			op2[j,i] = line[1]
			PMF[j,i] = line[2]
			if PMF[j,i] > 1E6:
				PMF[j,i] = None
	return op1, op2, PMF


### read my umbrella sampling metadata file
def readUSmeta(metaFile):
	ars.checkFileExist(metaFile, "metadata")
	with open(metaFile, 'r') as f:
		content = f.readlines()
	content = ars.cleanFileContent(content)
	nsim = len(content)-1
	OPs_eq = np.zeros(nsim)
	weights = np.zeros(nsim)
	for i in range(nsim):
		OPs_eq[i] = float(content[i+1].split()[0])
		weights[i] = float(content[i+1].split()[1])
	return OPs_eq, weights


### read my umbrella sampling metadata file
def readUSmeta2D(metaFile):
	ars.checkFileExist(metaFile, "metadata")
	with open(metaFile, 'r') as f:
		content = f.readlines()
	content = ars.cleanFileContent(content)
	nsim = len(content)-1
	op1s_eq = np.zeros(nsim)
	w1s = np.zeros(nsim)
	op2s_eq = np.zeros(nsim)
	w2s = np.zeros(nsim)
	for i in range(nsim):
		op1s_eq[i] = float(content[i+1].split()[0])
		w1s[i] = float(content[i+1].split()[1])
		op2s_eq[i] = float(content[i+1].split()[2])
		w2s[i] = float(content[i+1].split()[3])
	return op1s_eq, w1s, op2s_eq, w2s



### read cluster file
def readCluster(clusterFile):
	ars.checkFileExist(clusterFile, "cluster")
	with open(clusterFile, 'r') as f:
		content = f.readlines()
	content = ars.cleanFileContent(content)
	ncluster = int(len(content)/2)
	clusters = [None]*ncluster
	for c in range(ncluster):
		indices = content[1+c*2].split()
		clusters[c] = [None]*len(indices)
		for i in range(len(indices)):
			clusters[c][i] = int(indices[i])
	return clusters

	
### read file containing simulation folder names
def readCopies(copiesFile):
	ars.checkFileExist(copiesFile, "copies")
	with open(copiesFile, 'r') as f:
		content = f.readlines()
	content = ars.cleanFileContent(content)
	nsim = len(content)
	copyNames = [None]*nsim
	for i in range(nsim):
		copyNames[i] = content[i].split()[0]
	return copyNames


### remove blank lines and comments from file content
def cleanFileContent(content):
	cleaned = []

	### loop over lines
	for line in content:

		### remove leading and trailing whitespaces
		stripped = line.strip()

		### remove blank lines and whole-line comments
		if not stripped or stripped.startswith("#"):
			continue

		### remove in-line comments
		if "#" in stripped:
			stripped = stripped.split("#", 1)[0].strip()

		### add meaty line to cleaned content
		if stripped:
			cleaned.append(stripped)

	### result
	return cleaned


### load array of variables from pickle file
def unpickle(pklFile, dims=None, hush=False):

	### read file
	ars.checkFileExist(pklFile, "pickle")
	with open(pklFile, 'rb') as f:
		cucumber = pickle.load(f)

	### check and trim content
	if dims is not None:
		nvar = len(dims)

		### make into array if single value
		if nvar == 1:
			cucumber = [ cucumber ]

		### make sure pickle array is long enough
		if len(cucumber) < len(dims):
			print("Error: pickle array contained fewer elements than expected.\n")
			sys.exit(1)

		### trim pickle array if too long
		elif len(cucumber) > len(dims):
			if not hush:
				print("Flag: pickle array contained more elements than expected, ignoring some elements.")
			cucumber = cucumber[:len(dims)]

		### check variables
		for i in range(nvar):

			### unknown dimension
			if dims[i] == None:
				continue

			### single value expected
			elif dims[i] == 0:
				if not ars.isnumber(cucumber[i]):
					print(f"Error: Element {i+1} of the pickle array does not match the expected data type (number).\n")
					sys.exit(1)

			### if not single value, must be array
			elif not ars.isarray(cucumber[i]):
				print(f"Error: Element {i+1} of the pickle array does not match the expected data type (array).\n")
				sys.exit(1)

			### if numpy array, must have correct shape
			elif isinstance(cucumber[i], np.ndarray):
				if len(cucumber[i].shape) != dims[i]:
					print(f"Error: Element {i+1} of the pickle array does not have the expected shape ({dims[i]}).\n")
					sys.exit(1)

		### remove extra dimension if single value
		if nvar == 1:
			cucumber = cucumber[0]

	### result
	return cucumber


### search given file for references to arsenal functions and constants
def findArsReferences(searchFile=sys.argv[0], hush=False):

	### read content of search file
	ars.checkFileExist(searchFile, "search")
	with open(searchFile, 'r') as f:
		content = f.read()

	### look for arsenal references in the search file
	tree = ast.parse(content)
	ars_refs = set()
	for node in ast.walk(tree):
		if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id == "ars":
			ars_refs.add(node.attr)
	if "findArsReferences" in ars_refs:
		ars_refs.remove("findArsReferences")
	ars_refs = list(ars_refs)

	### print the results
	if not hush:
		print(f"Arsenal references in {os.path.basename(searchFile)}:")
		for i in range(len(ars_refs)):
			print(f"- {ars_refs[i]}")
	return ars_refs


################################################################################
### File Writers

### write lammps-style trajectory
def writeAtomDump(outDatFile, dbox3s, points, col2s='auto', steps_per_frame=1, setColor=True, quats=None):
	nstep = points.shape[0]
	npoint = points.shape[1]

	### interpret input
	if ars.isnumber(dbox3s):
		dbox3s = np.ones((nstep,3))*dbox3s
	elif ars.isarray(dbox3s) and ars.isnumber(dbox3s[0]) and len(dbox3s) == 3:
		dbox3s = np.ones((nstep,3))*dbox3s
	elif not ars.isarray(dbox3s) or len(dbox3s) != nstep or not ars.isarray(dbox3s[0]) or len(dbox3s[0]) != 3:
		print("Error: Cannot write atom dump - dbox3s must be number, nstep-element array, or nstep x 3 array.\n")
		sys.exit(1)
	if isinstance(col2s, str) and col2s == 'auto':
		col2s = np.ones(npoint, dtype=int)

	### count digits
	len_npoint = len(str(npoint))
	len_ncol2 = len(str(max(col2s)))

	### write file
	ars.initStatusBar("Writing file")
	with open(outDatFile,'w') as f:
		for i in range(nstep):
			len_dbox = len(str(int(max(dbox3s[i])/2)))
			f.write(f"ITEM: TIMESTEP\n{i*steps_per_frame}\n")
			f.write(f"ITEM: NUMBER OF ATOMS\n{npoint}\n")
			f.write(f"ITEM: BOX BOUNDS pp pp pp\n")
			f.write(f"-{dbox3s[i,0]/2:<{len_dbox+3}.2f} {dbox3s[i,0]/2:<{len_dbox+3}.2f} xlo xhi\n")
			f.write(f"-{dbox3s[i,1]/2:<{len_dbox+3}.2f} {dbox3s[i,1]/2:<{len_dbox+3}.2f} ylo yhi\n")
			f.write(f"-{dbox3s[i,2]/2:<{len_dbox+3}.2f} {dbox3s[i,2]/2:<{len_dbox+3}.2f} zlo zhi\n")
			if setColor:
				f.write("ITEM: ATOMS id type xs ys zs")
			else:
				f.write("ITEM: ATOMS id mol xs ys zs")
			if quats is not None:
				f.write(" orientation.w orientation.x orientation.y orientation.z")
			f.write("\n")
			for j in range(npoint):
				f.write(f"{j+1:<{len_npoint}} " + \
						f"{col2s[j]:<{len_ncol2}} " + \
						f"{points[i,j,0]/dbox3s[i,0]+1/2:10.8f} " + \
						f"{points[i,j,1]/dbox3s[i,1]+1/2:10.8f} " + \
						f"{points[i,j,2]/dbox3s[i,2]+1/2:10.8f}")
				if quats is not None:
					f.write(f" {quats[i,j,0]:11.8f}" + \
							f" {quats[i,j,1]:11.8f}" + \
							f" {quats[i,j,2]:11.8f}" + \
							f" {quats[i,j,3]:11.8f}")
				f.write("\n")
			ars.updateStatusBar(i,nstep)


### write lammps-style geometry
def writeGeo(geoFile, dbox3, r, molecules='auto', types='auto', bonds=None, angles=None, **kwargs):

	### additional keyword args
	natomType	= 'auto'	if 'natomType' not in kwargs else kwargs['natomType']
	nbondType	= 'auto'	if 'nbondType' not in kwargs else kwargs['nbondType']
	nangleType	= 'auto'	if 'nangleType' not in kwargs else kwargs['nangleType']
	masses		= 'auto'	if 'masses' not in kwargs else kwargs['masses']
	charges		= None		if 'charges' not in kwargs else kwargs['charges']
	extras		= None		if 'extras' not in kwargs else kwargs['extras']
	radii		= None		if 'radii' not in kwargs else kwargs['radii']
	quats		= None		if 'quats' not in kwargs else kwargs['quats']
	x_precision	= 2			if 'x_precision' not in kwargs else kwargs['x_precision']
	q_precision	= 4			if 'q_precision' not in kwargs else kwargs['q_precision']
	e_precision	= 4			if 'e_precision' not in kwargs else kwargs['e_precision']

	### notes
	# by convention, molecule/type/bond/angle indexing starts at 1, however, there is
	  # nothing in this function that requires this to be the case (it will print the
	  # values it is given).
	# bonds: nbond x 3 (bond type, atom 1, atom2) numpy array
	# angles: nangle x 4 (angle type, atom 1, atom2, atom 3) numpy array
	
	### count objects
	natom = len(r)
	nbond = len(bonds) if bonds is not None else 0
	nangle = len(angles) if angles is not None else 0

	### interpret required data
	if ars.isnumber(dbox3):
		dbox3 = np.ones(3)*dbox3
	elif not ars.isarray(dbox3) or len(dbox3) != 3:
		print("Flag: Not writing geometry file - dbox3 must be number or 3-element array.")
		return
	if isinstance(molecules, str) and molecules == 'auto':
		molecules = np.zeros(natom, dtype=int)
	if isinstance(types, str) and types == 'auto':
		types = np.ones(natom, dtype=int)

	### inerpret charges
	if charges is None:
		includeCharge = False
	elif isinstance(charges, str) and charges == 'auto':
		includeCharge = True
		charges = np.zeros(natom, dtype=int)
	elif ars.isarray(charges) and len(charges) == natom:
		includeCharge = True
	else:
		print("Flag: Not writing geometry file - charges must be 'auto' or natom-element array.")
		return

	### inerpret extras
	if extras is None:
		includeExtra = False
	elif ars.isarray(extras) and len(extras) == natom:
		includeExtra = True
	else:
		print("Flag: Not writing geometry file - extras must be array with natom elements in the first dimension.")
		return

	### check ellipsoid data
	if radii is not None and quats is None:
		print("Error: Ellipsoid radii provided without quaternions.\n")
		sys.exit(1)
	if radii is None and quats is not None:
		print("Error: Ellipsoid quaternions provided without radii.\n")
		sys.exit(1)

	### ellipsoid shape is written as diameters
	if radii is not None:
		diams = 2*np.asarray(radii)

	### numpify data
	r = np.asarray(r)
	molecules = np.asarray(molecules)
	types = np.asarray(types)
	bonds = np.asarray(bonds)
	angles = np.asarray(angles)
	charges = np.asarray(charges)
	extras = np.asarray(extras)

	### interpret object counts
	if isinstance(natomType, str) and natomType == 'auto':
		natomType = int(max(types))
	elif not ars.isinteger(natomType):
		print("Flag: Not writing geometry file - natomType must be 'auto' or integer.")
		return
	if isinstance(nbondType, str) and nbondType == 'auto':
		nbondType = int(max(bonds[:,0])) if nbond else 0
	elif not ars.isinteger(nbondType):
		print("Flag: Not writing geometry file - nbondType must be 'auto' or integer.")
		return
	if isinstance(nangleType, str) and nangleType == 'auto':
		nangleType = int(max(angles[:,0])) if nangle else 0
	elif not ars.isinteger(nangleType):
		print("Flag: Not writing geometry file - nangleType must be 'auto' or integer.")
		return

	### interpret masses
	if isinstance(masses, str) and masses == 'auto':
		masses = np.ones(natomType, dtype=int)
	elif not ars.isarray(masses) or len(masses) != natomType:
		print("Flag: Not writing geometry file - masses must be 'auto' or natomType-element array.")
		return

	### process extras
	if includeExtra:
		if len(extras.shape) == 1:
			extras = extras.reshape(-1,1)
		nextra = extras.shape[1]
		if ars.isinteger(e_precision):
			e_precision = [e_precision]*nextra
		elif not ars.isarray(e_precision) or len(e_precision) != nextra:
			print("Flag: Not writing geometry file - extra precision must be integer or nextra-element array.")
			return

	### count digits
	len_natom = len(str(natom))
	len_nbond = len(str(nbond))
	len_nangle = len(str(nangle))
	len_nobject = max([len_natom,len_nbond,len_nangle])
	len_nmolecule = len(str(int(max(molecules))))
	len_natomType = len(str(natomType))
	len_nbondType = len(str(nbondType))
	len_nangleType = len(str(nangleType))
	len_nobjectType = max([len_natomType,len_nbondType,len_nangleType])
	len_dbox3 = len(str(int(max(dbox3)/2)))

	### determine space for position data
	len_x = 1+len_dbox3
	if x_precision > 0:
		len_x += 1+x_precision

	### determine space for ellipsoid diameters
	if radii is not None:
		len_r = [None]*3
		for i in range(3):
			len_r[i] = len(str(int(max(diams[:,i]))))
			if x_precision > 0:
				len_r[i] += 1+x_precision

	### determine space for charge data
	if includeCharge:
		len_q = len(str(int(max(abs(charges)))))
		if min(charges) < 0:
			len_q += 1
		if q_precision > 0:
			len_q += 1+q_precision

	### determine space for extra data
	if includeExtra:
		len_e = [None]*nextra
		for i in range(nextra):
			len_e[i] = len(str(int(max(abs(extras[:,i])))))
			if min(extras[:,i]) < 0:
				len_e[i] += 1
			if e_precision[i] > 0:
				len_e[i] += 1+e_precision[i]

	### write to file
	with open(geoFile, 'w') as f:

		f.write("## Number of Objects\n")
		f.write(f"\t{natom:<{len_nobject}} atoms\n")
		if radii is not None:
			f.write(f"\t{natom:<{len_nobject}} ellipsoids\n")
		if nbond:
			f.write(f"\t{nbond:<{len_nobject}} bonds\n")
		if nangle:
			f.write(f"\t{nangle:<{len_nobject}} angles\n")

		f.write("\n## Number of Object Types\n")
		f.write(f"\t{natomType:<{len_nobjectType}} atom types\n")
		if nbondType:
			f.write(f"\t{nbondType:<{len_nobjectType}} bond types\n")
		if nangleType:
			f.write(f"\t{nangleType:<{len_nobjectType}} angle types\n")

		f.write("\n## Simulation Box\n")
		f.write(f"\t{-dbox3[0]/2:>{len_x}.{x_precision}f} {dbox3[0]/2:>{len_x-1}.{x_precision}f} xlo xhi\n")
		f.write(f"\t{-dbox3[1]/2:>{len_x}.{x_precision}f} {dbox3[1]/2:>{len_x-1}.{x_precision}f} ylo yhi\n")
		f.write(f"\t{-dbox3[2]/2:>{len_x}.{x_precision}f} {dbox3[2]/2:>{len_x-1}.{x_precision}f} zlo zhi\n")

		f.write("\nMasses\n\n")
		for i in range(natomType):
			f.write(f"\t{i+1:<{len_natomType}} {masses[i]}\n")

		f.write("\nAtoms\n\n")
		for i in range(natom):
			f.write(f"\t{i+1:<{len_natom}} ")
			if radii is None:
				f.write(f"{int(molecules[i]):<{len_nmolecule}} ")
			f.write(f"{int(types[i]):<{len_natomType}} ")
			if radii is None and includeCharge:
				f.write(f"{charges[i]:>{len_q}.{q_precision}f} ")
			f.write(f"{r[i,0]:>{len_x}.{x_precision}f} " + \
					f"{r[i,1]:>{len_x}.{x_precision}f} " + \
					f"{r[i,2]:>{len_x}.{x_precision}f}")
			if radii is None:
				f.write("\n")
			else:
				f.write(f" {int(molecules[i]):<{len_nmolecule}} ")
				if includeCharge:
					f.write(f"{charges[i]:>{len_q}.{q_precision}f} ")
				f.write("1 1\n")

		if radii is not None:
			f.write("\nEllipsoids\n\n")
			for i in range(natom):
				f.write(f"\t{i+1:<{len_natom}} " + \
						f"{diams[i,0]:>{len_r[0]}.{x_precision}f} " + \
						f"{diams[i,1]:>{len_r[1]}.{x_precision}f} " + \
						f"{diams[i,2]:>{len_r[2]}.{x_precision}f} " + \
						f"{quats[i,0]:>11.8f} " + \
						f"{quats[i,1]:>11.8f} " + \
						f"{quats[i,2]:>11.8f} " + \
						f"{quats[i,3]:>11.8f}\n")

		if nbond:
			f.write("\nBonds\n\n")
			for i in range(nbond):
				f.write(f"\t{i+1:<{len_nbond}} " + \
						f"{int(bonds[i,0]):<{len_nbondType}} " + \
						f"{int(bonds[i,1]):<{len_natom}} " + \
						f"{int(bonds[i,2]):<{len_natom}}\n")

		if nangle:
			f.write("\nAngles\n\n")
			for i in range(nangle):
				f.write(f"\t{i+1:<{len_nangle}} " + \
						f"{int(angles[i,0]):<{len_nangleType}} " + \
						f"{int(angles[i,1]):<{len_natom}} " + \
						f"{int(angles[i,2]):<{len_natom}} " + \
						f"{int(angles[i,3]):<{len_natom}}\n")

		if includeExtra:
			f.write("\nExtras\n\n")
			for i in range(natom):
				f.write(f"\t{i+1:<{len_natom}}")
				for j in range(nextra):
					f.write(f" {extras[i][j]:>{len_e[j]}.{e_precision[j]}f}")
				f.write("\n")


### write oxDNA configuration file
def writeOxDNA(datFile, points, axes, dbox):

	### add time dimension if necessary
	points = ars.padDims(points,3)[0]
	axes = ars.padDims(axes,4)[0]

	### get counts
	nstep = points.shape[0]
	nbead = points.shape[1]

	### write file
	with open(datFile, 'w') as f:
		for i in range(nstep):

			### header
			f.write(f"t = {i}\n")
			f.write(f"b = {dbox} {dbox} {dbox}\n")
			f.write("E = 0 0 0\n")

			### potisions
			for j in range(nbead):
				x, y, z = points[i,j]
				a1x, a1y, a1z = axes[i,j,0]
				a3x, a3y, a3z = axes[i,j,2]
				f.write(f"{x} {y} {z} {a1x} {a1y} {a1z} {a3x} {a3y} {a3z}\n")


### write cluster file
def writeCluster(clusterFile, clusters):
	ncluster = len(clusters)
	with open(clusterFile,'w') as f:
		for i in range(ncluster):
			f.write(f"CLUSTER {i+1}\n")
			for j in range(len(clusters[i])):
				f.write(f"{clusters[i][j]} ")
			f.write("\n")


### load array of variables into pickle file
def makePickle(pklFile, cucumber):
	with open(pklFile, 'wb') as f:
		pickle.dump(cucumber, f)


### create arsenal file that contains only the functions/constants necessary for the scripts in a given folder
def deployArsenal(srcFold=None):
	
	### location of arsenal file and deployed arsenal file
	if srcFold is None:
		srcFold = os.getcwd() + "/"
	arsFile = "/Users/dduke/Programs/arsenal/arsenal.py"
	arsDepFile = srcFold + "armament.py"

	### remove old deployed arsenal file
	if ars.checkFileExist(arsDepFile, "deployed arsenal", required=False, hush=True):
		os.remove(arsDepFile)

	### get arsenal code
	checkFileExist(arsFile, 'arsenal')
	with open(arsFile, 'r') as f:
		ars_code = f.readlines()
	
	### gather all arsenal top-level function definitions and constants
	ars_tree = ast.parse("".join(ars_code))
	ars_functions = {}
	ars_constants = {}
	for node in ars_tree.body:
		if isinstance(node, ast.FunctionDef) and node.name != "deployArsenal":
			start_line = node.lineno - 2
			end_line = max(child.end_lineno for child in ast.walk(node) if hasattr(child, 'end_lineno'))
			ars_functions[node.name] = (start_line, end_line)
		elif isinstance(node, (ast.Assign, ast.AnnAssign)):
			target = node.targets[0] if isinstance(node, ast.Assign) else node.target
			if isinstance(target, ast.Name):
				ars_constants[target.id] = node.lineno - 1
	
	### find all arsenal references
	ars_refs = []    
	for root, dirs, files in os.walk(srcFold):
		dirs[:] = [d for d in dirs if not d.startswith(".") and d != "__pycache__"]
		for file in files:
			if file.endswith(".py"):
				srcFile = os.path.join(root, file)
				ars_refs.extend(ars.findArsReferences(srcFile, hush=True))
	
	### write deployed arsenal file
	deployed_functions = []
	deployed_constants = []
	with open(arsDepFile, 'w') as f:
		for const in ars_constants.keys():
			if const in ars_refs:
				deployed_constants.append(const)
				line = ars_constants[const]
				f.writelines(ars_code[line:line + 1])
		if deployed_constants:
			f.write("\n")
		for func in ars_functions.keys():
			if func in ars_refs:
				deployed_functions.append(func)
				start, end = ars_functions[func]
				f.writelines(ars_code[start:end])
				f.write("\n\n")

	### check for self-references
	while True:
		ars_refs = ars.findArsReferences(arsDepFile, hush=True)
		deployed_names = set(deployed_functions) | set(deployed_constants)
		ars_refs = [item for item in ars_refs if item not in deployed_names]
		
		### check for references to unknown functions/constants
		unknown_refs = [item for item in ars_refs if item not in ars_functions and item not in ars_constants]
		if unknown_refs:
			print(f"Warning: referenced but not found in arsenal.py, skipping: {unknown_refs}")

		### parse references
		if len(ars_refs) == 0:
			break
		with open(arsDepFile, 'a') as f:
			for const in ars_constants.keys():
				if const in ars_refs:
					deployed_constants.append(const)
					line = ars_constants[const]
					f.writelines(ars_code[line:line + 1])
					f.write("\n\n")
			for func in ars_functions.keys():
				if func in ars_refs:
					deployed_functions.append(func)
					start, end = ars_functions[func]
					f.writelines(ars_code[start:end])
					f.write("\n\n")

	### read contents of deployed arsenal file
	with open(arsDepFile, 'r') as f:
		ars_dep_code = f.readlines()
	ars_dep_tree = ast.parse("".join(ars_dep_code))
	
	### extract all function references in deployed arsenal
	all_refs = set()
	for node in ast.walk(ars_dep_tree):
		if isinstance(node, ast.Name):
			all_refs.add(node.id)
	
	### extract initial imports in arsenal code
	imports = []
	for i, line in enumerate(ars_code):
		if line.strip() == "":
			break
		if line.strip().startswith("import") or line.strip().startswith("from"):
			if line.strip() == "import arsenal as ars":
				imports.append("import armament as ars")
			else:
				imports.append(line.strip())
	
	### compile list of imports referenced in deployed arsenal
	used_imports = []
	for imp in imports:
		
		### handle "from module import ..."
		if imp.startswith("from"):
			module, _, items = imp.partition("import")
			module = module.strip()[5:]  # Remove "from "
			items = [item.strip() for item in items.split(",")]
			used_items = [item for item in items if item.split()[0] in all_refs]
			if used_items:
				used_imports.append(f"from {module} import {', '.join(used_items)}")
		
		### handle "import module" or "import module as alias"
		elif imp.startswith("import"):
			parts = imp[7:].strip().split(" as ")
			module = parts[0].strip()
			alias = parts[1].strip() if len(parts) > 1 else module
			if module in all_refs or alias in all_refs:
				used_imports.append(imp)
	
	### re-write deployed arsenal with the used imports
	with open(arsDepFile, 'w') as f:
		f.writelines(line + "\n" for line in used_imports)
		f.write("\n")
		f.writelines(ars_dep_code)


################################################################################
### Plotting

### set pretty matplotlib defaults
def magicPlot(pubReady=False, useTex=False, **kwargs):

	### adjust defaults
	if pubReady:
		ars.shy = 0.1
		ars.pdy = 0.2

	### additional keyword args
	font		= None		if 'font' not in kwargs else kwargs['font']
	pad_x		= ars.pdx	if 'pad_x' not in kwargs else kwargs['pad_x']
	pad_y		= ars.pdy	if 'pad_y' not in kwargs else kwargs['pad_y']
	size		= None		if 'size' not in kwargs else kwargs['size']
	
	### determine font size
	if not pubReady:
		fontsize = 14
	else:
		fontsize = 18

	### determine font
	if font is None:
		if not useTex:
			font = 'Helvetica'
		else:
			font = 'Times'

	### calculate size
	if size is None:
		size = 8+pad_x, 6+pad_y

	### set default magic settings
	params = {
		'figure.figsize'		: size,
		'font.family'			: font,
		'text.usetex'			: useTex,
		'lines.linewidth'		: 1.5,
		'lines.markersize'		: 6,
		'lines.markeredgecolor'	: 'none',
		'errorbar.capsize'		: 3,
		'legend.fontsize'		: fontsize,
		'xtick.labelsize'		: fontsize,
		'ytick.labelsize'		: fontsize,
		'axes.labelsize'		: fontsize,
		'axes.titlesize'		: fontsize+2,
		'axes.axisbelow'		: True,
		'grid.color'			: (0.5, 0.5, 0.5, 0.3)
	}
	plt.rcParams.update(params)


### wrapper for showing plots
def show():
	plt.show()


### wrapper for showing legends
def legend():
	plt.legend()


### set up figure
def initFig(figLabel='auto', Xlabel=None, Ylabel=None, Xlim=None, Ylim=None, title=None, ax=None, figLabelAuto="Figure", **kwargs):

	### additional keyword args
	getAx			= False		if 'getAx' not in kwargs else kwargs['getAx']
	projection		= None		if 'projection' not in kwargs else kwargs['projection']
	shift_x			= ars.shx	if 'shift_x' not in kwargs else kwargs['shift_x']
	shift_y			= ars.shy	if 'shift_y' not in kwargs else kwargs['shift_y']
	scale_x			= ars.scx	if 'scale_x' not in kwargs else kwargs['scale_x']
	scale_y			= ars.scy	if 'scale_y' not in kwargs else kwargs['scale_y']
	xticks			= None		if 'xticks' not in kwargs else kwargs['xticks']
	yticks			= None		if 'yticks' not in kwargs else kwargs['yticks']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']

	### initialize figure
	if ax is not None:
		plt.sca(ax)
		fig = plt.gcf()
		if figLabel != 'auto' and figLabel != figLabelAuto:
			print("Warning: Unused figure label input.")
	else:
		if figLabel == 'auto':
			fig = plt.figure(figLabelAuto)
		else:
			fig = plt.figure(str(figLabel))
		if fig.axes:
			ax = fig.axes[0]
		else:
			ax = fig.add_subplot(projection=projection)

	### position axis
	if not boxAsIs:
		size = fig.get_size_inches()
		x0 = 1/size[0]*( shift_x + 0.125*8 )
		dx = 1/size[0]*( scale_x*0.775*8 )
		y0 = 1/size[1]*( shift_y + 0.11*6 )
		dy = 1/size[1]*( scale_y*0.77*6 )
		ax.set_position([x0, y0, dx, dy])

	### configure figure
	if Xlim is not None:
		ax.set_xlim(Xlim)
	if Ylim is not None:
		ax.set_ylim(Ylim)
	if Xlabel is not None:
		ax.set_xlabel(Xlabel)
	if Ylabel is not None:
		ax.set_ylabel(Ylabel)
	if title is not None:
		ax.set_title(title)
	if xticks is not None:
		ax.set_xticks(xticks)
	if yticks is not None:
		ax.set_yticks(yticks)

	### results
	output = [ fig ]
	if getAx: output.append(ax)
	if len(output) == 1: output = output[0]
	return output


### set current figure to given label, get axes
def getFigAx(figLabel):
	fig = plt.figure(figLabel)
	ax = fig.axes[0]
	return fig, ax


### plot the convergence of a varaible
def plotConv(A, figLabel='auto', Alabel=None, Alim='auto', title=None, **kwargs):
	
	### additional keyword args
	Xlabel			= None		if 'Xlabel' not in kwargs else kwargs['Xlabel']
	Xlim			= 'auto'	if 'Xlim' not in kwargs else kwargs['Xlim']
	dt_per_frame 	= None 		if 'dt_per_frame' not in kwargs else kwargs['dt_per_frame']
	plotAsLine		= False		if 'plotAsLine' not in kwargs else kwargs['plotAsLine']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	intTicks		= False		if 'intTicks' not in kwargs else kwargs['intTicks']
	ax 				= None 		if 'ax' not in kwargs else kwargs['ax']

	### numpify data
	A = np.asarray(A, dtype=float)

	### process y-axis limits
	if isinstance(Alim, str) and Alim == 'auto':
		Amin = min(A); Amax = max(A)
		if Amax > Amin:
			Alim = [ Amin-(Amax-Amin)*0.6, Amax+(Amax-Amin)*0.4 ]
		else:
			Alim = [ Amin-6, Amin+4 ]
	elif not ars.isarray(Alim) or len(Alim) != 2:
		print("Flag: Not setting convergence plot y-axis limits - Alim must be either 'auto' or 2-element array.")
		Alim = None

	### process x-axis limits
	if isinstance(Xlim, str) and Xlim == 'auto':
		Xlim = [ 0, len(A)-1 ]
	elif not ars.isarray(Xlim) or len(Xlim) != 2:
		print("Flag: Not setting convergence plot x-axis limits - Xlim must be either 'auto' or 2-element array.")
		return

	### process x-axis label
	if Xlabel == 'auto':
		if dt_per_frame == 'auto':
			Xlabel = "Time Step"
		else:
			Xlabel = "Time"

	### process time step
	if dt_per_frame is None:
		time = np.arange(len(A))
	elif ars.isnumber(dt_per_frame):
		time = np.arange(len(A))*dt_per_frame
	else:
		print("Flag: Skipping convergence plot - time step must be either 'auto' or number.")
		return

	### calculate mean and sem
	avg = np.zeros(len(A))
	sem = np.zeros(len(A))
	for i in range(len(A)):
		avg[i] = np.nanmean(A[0:i+1])
		if i > 0:
			sem[i] = ars.calcSEMautocorr(A[0:i+1], hush=True)

	### initialize figure
	ars.initFig(figLabel, Xlabel, Alabel, Xlim, Alim, title, ax, "Conv", boxAsIs=boxAsIs)

	### make y-axis ticks integers
	if intTicks:
		plt.gca().yaxis.set_major_locator(MaxNLocator(integer=True))

	### plot data
	if not plotAsLine:
		plt.scatter(time, A, color='green')
	else:
		plt.plot(time, A, color='green')

	### plot average
	plt.plot(time, avg, color='purple')
	plt.fill_between(time, avg+sem, avg-sem, color='purple', alpha=0.3, linewidth=0)
	plt.legend(['Data','Mean','SEM'], loc='lower right')

	### result
	return avg[-1], sem[-1]


### plot a some nice points
def plotPoints(X, Y, figLabel='auto', Xlabel=None, Ylabel=None, Xlim=None, Ylim=None, title=None, **kwargs):
	
	### additional keyword args
	S				= None		if 'S' not in kwargs else kwargs['S']
	marker			= 'o'		if 'marker' not in kwargs else kwargs['marker']
	color			= 'black'	if 'color' not in kwargs else kwargs['color']
	edgecolor		= None		if 'edgecolor' not in kwargs else kwargs['edgecolor']
	edgewidth		= 0			if 'edgewidth' not in kwargs else kwargs['edgewidth']
	alpha			= None		if 'alpha' not in kwargs else kwargs['alpha']
	zorder			= None		if 'zorder' not in kwargs else kwargs['zorder']
	label			= None		if 'label' not in kwargs else kwargs['label']
	E				= None		if 'E' not in kwargs else kwargs['E']
	errcolor		= None		if 'errcolor' not in kwargs else kwargs['errcolor']
	errcapsize		= None		if 'errcapsize' not in kwargs else kwargs['errcapsize']
	errlinewidth	= None		if 'errlinewidth' not in kwargs else kwargs['errlinewidth']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']

	### numpify data
	X = np.asarray(X, dtype=float)
	Y = np.asarray(Y, dtype=float)

	### adjust markersize for scatter
	if S is not None:
		S = np.asarray(S, dtype=float)
		S = S**2 

	### initialize figure
	ars.initFig(figLabel, Xlabel, Ylabel, Xlim, Ylim, title, ax, "Points", boxAsIs=boxAsIs)

	### plot points
	plt.scatter(X, Y, S, marker=marker, color=color, edgecolor=edgecolor, linewidths=edgewidth, alpha=alpha, zorder=zorder, label=label)

	### set auto errorbar color
	if isinstance(errcolor, str) and errcolor == 'auto':
		errcolor = color

	### plot errorbars
	if E is not None:
		plt.errorbar(X, Y, E, fmt='none', ecolor=errcolor, capsize=errcapsize, linewidth=errlinewidth, capthick=errlinewidth)


### plot a nice line
def plotLine(X, Y=None, figLabel='auto', Xlabel=None, Ylabel=None, Xlim=None, Ylim=None, title=None, **kwargs):

	### additional keyword args
	color			= None		if 'color' not in kwargs else kwargs['color']
	linestyle		= '-'		if 'linestyle' not in kwargs else kwargs['linestyle']
	linewidth		= None		if 'linewidth' not in kwargs else kwargs['linewidth']
	drawstyle		= None		if 'drawstyle' not in kwargs else kwargs['drawstyle']
	marker			= None		if 'marker' not in kwargs else kwargs['marker']
	markersize		= None		if 'markersize' not in kwargs else kwargs['markersize']
	markeredgewidth	= 'auto'	if 'markeredgewidth' not in kwargs else kwargs['markeredgewidth']
	alpha			= None		if 'alpha' not in kwargs else kwargs['alpha']
	zorder			= None		if 'zorder' not in kwargs else kwargs['zorder']
	label			= None		if 'label' not in kwargs else kwargs['label']
	E				= None		if 'E' not in kwargs else kwargs['E']
	errcolor		= 'auto'	if 'errcolor' not in kwargs else kwargs['errcolor']
	errcapsize		= None		if 'errcapsize' not in kwargs else kwargs['errcapsize']
	errlinewidth	= None		if 'errlinewidth' not in kwargs else kwargs['errlinewidth']
	shadeE			= False		if 'shadeE' not in kwargs else kwargs['shadeE']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']

	### make up X
	if Y is None:
		Y = X
		X = np.arange(len(Y))

	### numpify data
	X = np.asarray(X, dtype=float)
	Y = np.asarray(Y, dtype=float)
	if E is not None:
		E = np.asarray(E, dtype=float)

	### process marker
	if isinstance(markeredgewidth, str) and markeredgewidth == 'auto':
		markeredgewidth = 0
		markeredgecolor = None
		markerfacecolor = color
	elif ars.isnumber(markeredgewidth):
		markeredgecolor = color
		markerfacecolor = 'white'
	else:
		print("Flag: Skipping line plot - markeredgewidth must be 'auto' or number.")
		return

	### initialize figure
	ars.initFig(figLabel, Xlabel, Ylabel, Xlim, Ylim, title, ax, "Line", boxAsIs=boxAsIs)

	### plot line
	line = plt.plot(X, Y, color=color, linestyle=linestyle, linewidth=linewidth, drawstyle=drawstyle, marker=marker, markersize=markersize, mew=markeredgewidth, mec=markeredgecolor, mfc=markerfacecolor, alpha=alpha, zorder=zorder,label=label)[0]
	color = mcolors.to_rgb(line.get_color())

	### add legend
	if label is not None:
		plt.legend()

	### set auto errorbar color
	if isinstance(errcolor, str) and errcolor == 'auto':
		errcolor = color

	### plot errorbars
	if E is not None:
		if not shadeE:
			plt.errorbar(X, Y, E, fmt='none', ecolor=errcolor, capsize=errcapsize, elinewidth=errlinewidth, capthick=errlinewidth)
		else:
			plt.fill_between(X, Y-E, Y+E, color=errcolor, alpha=0.2, linewidth=0)


### plot a nice vertical line
def plotVline(x, figLabel='auto', Xlabel=None, Ylabel=None, Xlim=None, Ylim=None, title=None, **kwargs):

	### additional keyword args
	color			= None		if 'color' not in kwargs else kwargs['color']
	linestyle		= '-'		if 'linestyle' not in kwargs else kwargs['linestyle']
	linewidth		= None		if 'linewidth' not in kwargs else kwargs['linewidth']
	alpha			= None		if 'alpha' not in kwargs else kwargs['alpha']
	zorder			= None		if 'zorder' not in kwargs else kwargs['zorder']
	label			= None		if 'label' not in kwargs else kwargs['label']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']

	### initialize figure
	ars.initFig(figLabel, Xlabel, Ylabel, Xlim, Ylim, title, ax, "Line", boxAsIs=boxAsIs)

	### plot line
	line = plt.axvline(x, color=color, linestyle=linestyle, linewidth=linewidth, alpha=alpha, zorder=zorder, label=label)
	color = mcolors.to_rgb(line.get_color())

	### add legend
	if label is not None:
		plt.legend()


### plot a nice horizontal line
def plotHline(y, figLabel='auto', Xlabel=None, Ylabel=None, Xlim=None, Ylim=None, title=None, **kwargs):

	### additional keyword args
	color			= None		if 'color' not in kwargs else kwargs['color']
	linestyle		= '-'		if 'linestyle' not in kwargs else kwargs['linestyle']
	linewidth		= None		if 'linewidth' not in kwargs else kwargs['linewidth']
	alpha			= None		if 'alpha' not in kwargs else kwargs['alpha']
	zorder			= None		if 'zorder' not in kwargs else kwargs['zorder']
	label			= None		if 'label' not in kwargs else kwargs['label']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']

	### initialize figure
	ars.initFig(figLabel, Xlabel, Ylabel, Xlim, Ylim, title, ax, "Line", boxAsIs=boxAsIs)

	### plot line
	line = plt.axhline(y, color=color, linestyle=linestyle, linewidth=linewidth, alpha=alpha, zorder=zorder, label=label)
	color = mcolors.to_rgb(line.get_color())

	### add legend
	if label is not None:
		plt.legend()


### plot a nice 2D landscape
def plotLandscape(X, Y, Z, figLabel='auto', Xlabel=None, Ylabel=None, Zlabel=None, Xlim=None, Ylim=None, Zlim=None, title=None, **kwargs):

	### additional keyword args
	nlevel			= 20		if 'nlevel' not in kwargs else kwargs['nlevel']
	alpha			= None		if 'alpha' not in kwargs else kwargs['alpha']
	noBorder		= False		if 'noBorder' not in kwargs else kwargs['noBorder']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	cbar_pad		= 0.32		if 'cbar_pad' not in kwargs else kwargs['cbar_pad']
	cbar_width		= 0.23		if 'cbar_aspect' not in kwargs else kwargs['cbar_aspect']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']

	### numpify data
	X = np.asarray(X, dtype=float)
	Y = np.asarray(Y, dtype=float)
	Z = np.asarray(Z, dtype=float)
	Z_finite = Z[np.isfinite(Z)]

	### interpret input
	if Zlim is None:
		Zlim = [ np.nanmin(Z_finite), np.nanmax(Z_finite) ]
		extend = 'neither'
	elif ars.isnumber(Zlim):
		Zlim = [ np.nanmin(Z_finite), Zlim ]
		if Zlim[1] < np.nanmax(Z_finite):
			extend = 'max'
		else:
			extend = 'neither'
	elif ars.isarray(Zlim) and len(Zlim) == 2:
		if Zlim[0] > np.nanmin(Z_finite) and Zlim[1] < np.nanmax(Z_finite):
			extend = 'both'
		elif Zlim[0] > np.nanmin(Z_finite):
			extend = 'min'
		elif Zlim[1] < np.nanmax(Z_finite):
			extend = 'max'
		else:
			extend = 'neither'
	else:
		print("Flag: Skipping landscape plot - z-axis limit must be integer or 2-element array.")
		return

	### initialize figure
	ax = ars.initFig(figLabel, Xlabel, Ylabel, Xlim, Ylim, title, ax, "Landscape", boxAsIs=boxAsIs, getAx=True)[1]
	
	### calculate landscape contour levels
	levels = np.linspace(Zlim[0], Zlim[1], nlevel)
	levels_fine = np.linspace(Zlim[0], Zlim[1], nlevel*2-1)
	Z_clipped = np.clip(Z, Zlim[0], Zlim[1])

	### plot landscape 
	cf = plt.contourf(X, Y, Z, levels=levels_fine, extend=extend)
	if not noBorder: plt.contour(X, Y, Z_clipped, levels=levels, colors='k', linewidths=0.2)
	
	### colorbar axis
	box = ax.get_position()
	size = plt.figure(figLabel).get_size_inches()
	dx_ax_inches = (box.x1-box.x0)*size[0]
	x0 = (dx_ax_inches+cbar_pad) / dx_ax_inches
	dx = cbar_width / dx_ax_inches
	cax = ax.inset_axes([x0, 0, dx, 1])

	### plot colorbar
	cb = plt.colorbar(cf, cax=cax, label=Zlabel)
	cb.locator = MaxNLocator(integer=True)
	cb.update_ticks()


### plot distributions as points, violin, or box plots
def plotDists(As, figLabel='auto', Alabel=None, Alim=None, title=None, **kwargs):

	### additional keyword args
	X				= None		if 'X' not in kwargs else kwargs['X']
	Xlabel			= None		if 'Xlabel' not in kwargs else kwargs['Xlabel']
	Xlim			= None		if 'Xlim' not in kwargs else kwargs['Xlim']
	plotPoints		= 'auto'	if 'plotPoints' not in kwargs else kwargs['plotPoints']
	plotViolin		= False		if 'plotViolin' not in kwargs else kwargs['plotViolin']
	plotBox			= False		if 'plotBox' not in kwargs else kwargs['plotBox']
	boxInViolin		= False		if 'boxInViolin' not in kwargs else kwargs['boxInViolin']
	plotAvgs		= False		if 'plotAvgs' not in kwargs else kwargs['plotAvgs']
	plotMeds		= True		if 'plotMeds' not in kwargs else kwargs['plotMeds']
	color			= None		if 'color' not in kwargs else kwargs['color']
	edgecolor		= 'grey'	if 'edgecolor' not in kwargs else kwargs['edgecolor']
	alpha			= 0.4		if 'alpha' not in kwargs else kwargs['alpha']
	edgealpha		= 1			if 'edgealpha' not in kwargs else kwargs['edgealpha']
	pointalpha		= 0.1		if 'pointalpha' not in kwargs else kwargs['pointalpha']
	flieralpha		= 0.6		if 'flieralpha' not in kwargs else kwargs['flieralpha']
	label			= None		if 'label' not in kwargs else kwargs['label']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']

	### ensure valid input
	if isinstance(plotPoints, str) and plotPoints == 'auto':
		plotPoints = True
		if plotViolin or plotBox:
			plotPoints = False
	if plotPoints + plotViolin + plotBox != 1:
		print("Flag: Skipping distributions plot - exactly one plot type (points, violin, box) should be true.")
		return
	if plotPoints and color is None:
		color = 'purple'

	### transform into list of vectors
	As = [ A for A in As ]
	avgs = [ np.mean(A) for A in As ]
	meds = [ np.median(A) for A in As ]

	### initialize figure
	ars.initFig(figLabel, Xlabel, Alabel, Xlim, Alim, title, ax, "Dists", boxAsIs=boxAsIs)

	### point plot
	if plotPoints:
		stds = [ np.std(A) for A in As ]
		lens = [ len(A) for A in As ]
		Xs = np.repeat(X, lens)
		ars.plotPoints(Xs, As, color='black', alpha=pointalpha, figLabel=figLabel)
		if plotAvgs:
			ars.plotPoints(X, avgs, S=12, E=stds, errcapsize=6, errlinewidth=2, errcolor=color, figLabel=figLabel)
		if plotMeds:
			ars.plotPoints(X, meds, S=12, figLabel=figLabel)

	### nice plot
	if plotViolin or plotBox:
		w = 0.5
		if X is not None:
			X_sorted = np.sort(X)
			w = min(X_sorted[1:]-X_sorted[:-1])/2

		### violin plot
		if plotViolin:
			vs = plt.violinplot(As, positions=X, widths=w, showextrema=False)
			for vb in vs['bodies']:
				vb.set_alpha(alpha)
				vb.set_edgecolor('none')
			vs = plt.violinplot(As, positions=X, widths=w, showextrema=False)
			for vb in vs['bodies']:
				vb.set_facecolor('none')
				vb.set_alpha(edgealpha)
				vb.set_edgecolor(edgecolor)

			### box inside violin
			if not boxInViolin:
				if plotAvgs:
					ars.plotPoints(X, avgs, color='black', figLabel=figLabel, zorder=3)
				if plotMeds:
					ars.plotPoints(X, meds, color='black', figLabel=figLabel, zorder=3)
			else:
				q1s, q3s = np.transpose([np.percentile(A, [25, 75]) for A in As])
				mins = np.array([a.min() for a in As])
				maxs = np.array([a.max() for a in As])
				ars.plotPoints(X, meds, color='white', S=8, figLabel=figLabel, zorder=3)
				plt.vlines(X, mins, maxs, color=edgecolor, alpha=edgealpha, linewidth=1)
				plt.vlines(X, q1s, q3s, color='black', linewidth=4)

		### box plot
		if plotBox:
			plt.boxplot(As, positions=X, widths=w, patch_artist=True, manage_ticks=False,
				boxprops=dict(facecolor=color, alpha=alpha, edgecolor='none'),
				medianprops=dict(color='none'), whiskerprops=dict(color='none'), capprops=dict(color='none'), flierprops=dict(color='none'))
			plt.boxplot(As, positions=X, widths=w, patch_artist=True, manage_ticks=False,
				medianprops=dict(color='black', linewidth=2),
				boxprops=dict(facecolor='none', edgecolor=edgecolor, alpha=edgealpha),
				whiskerprops=dict(color=edgecolor, alpha=edgealpha, linestyle='--'),
				capprops=dict(color=edgecolor, alpha=edgealpha),
				flierprops=dict(color=edgecolor, alpha=flieralpha))


### plot a nice histogram
def plotHist(A, figLabel='auto', Alabel=None, nbin='auto', Alim_bin='auto', Alim_plot='auto', title=None, **kwargs):

	### additional keyword args
	useDensity		= False		if 'useDensity' not in kwargs else kwargs['useDensity']
	Ylabel			= 'auto'	if 'Ylabel' not in kwargs else kwargs['Ylabel']
	Ylim			= 'auto'	if 'Ylim' not in kwargs else kwargs['Ylim']
	weights			= None		if 'weights' not in kwargs else kwargs['weights']
	assumeIID		= False		if 'assumeIID' not in kwargs else kwargs['assumeIID']
	plotBins		= True		if 'plotBins' not in kwargs else kwargs['plotBins']
	plotSteps		= False		if 'plotSteps' not in kwargs else kwargs['plotSteps']
	plotLine		= False		if 'plotLine' not in kwargs else kwargs['plotLine']
	plotGauss		= False		if 'plotGauss' not in kwargs else kwargs['plotGauss']
	plotNorm		= False		if 'plotNorm' not in kwargs else kwargs['plotNorm']
	plotLogNorm		= False		if 'plotLogNorm' not in kwargs else kwargs['plotLogNorm']
	color			= None		if 'color' not in kwargs else kwargs['color']
	edgecolor		= 'auto'	if 'edgecolor' not in kwargs else kwargs['edgecolor']
	alpha			= 0.6		if 'alpha' not in kwargs else kwargs['alpha']
	edgealpha		= 1			if 'edgealpha' not in kwargs else kwargs['edgealpha']
	label			= None		if 'label' not in kwargs else kwargs['label']
	gauss_label		= 'auto'	if 'gauss_label' not in kwargs else kwargs['gauss_label']
	gauss_color		= 'match'	if 'gauss_color' not in kwargs else kwargs['gauss_color']
	norm_label		= 'auto'	if 'norm_label' not in kwargs else kwargs['norm_label']
	norm_color		= 'match'	if 'norm_color' not in kwargs else kwargs['norm_color']
	logNorm_label	= 'auto'	if 'logNorm_label' not in kwargs else kwargs['logNorm_label']
	logNorm_color	= 'match'	if 'logNorm_color' not in kwargs else kwargs['logNorm_color']
	plotErrSR		= False		if 'plotErrSR' not in kwargs else kwargs['plotErrSR']
	plotErrBS		= False		if 'plotErrBS' not in kwargs else kwargs['plotErrBS']
	plotGaussErr	= False		if 'plotGaussErr' not in kwargs else kwargs['plotGaussErr']
	plotNormErr		= False		if 'plotNormErr' not in kwargs else kwargs['plotNormErr']
	plotLogNormErr	= False		if 'plotLogNormErr' not in kwargs else kwargs['plotLogNormErr']
	rng				= 'auto'	if 'rng' not in kwargs else kwargs['rng']
	sigma_CI		= 1			if 'sigma_CI' not in kwargs else kwargs['sigma_CI']
	errcolor		= 'auto'	if 'errcolor' not in kwargs else kwargs['errcolor']
	plotAvg			= False		if 'plotAvg' not in kwargs else kwargs['plotAvg']
	plotMed			= False		if 'plotMed' not in kwargs else kwargs['plotMed']
	plotStd			= False		if 'plotStd' not in kwargs else kwargs['plotStd']
	avg_label		= 'auto'	if 'avg_label' not in kwargs else kwargs['avg_label']
	med_label		= 'auto'	if 'med_label' not in kwargs else kwargs['med_label']
	std_label		= 'auto'	if 'std_label' not in kwargs else kwargs['std_label']
	avg_color		= 'red'		if 'avg_color' not in kwargs else kwargs['avg_color']
	med_color		= 'red'		if 'med_color' not in kwargs else kwargs['med_color']
	std_color		= 'red'		if 'std_color' not in kwargs else kwargs['std_color']
	avg_precision	= 2			if 'avg_precision' not in kwargs else kwargs['avg_precision']
	med_precision	= 2			if 'med_precision' not in kwargs else kwargs['med_precision']
	std_precision	= 2			if 'std_precision' not in kwargs else kwargs['std_precision']
	xtick_spacing	= None		if 'xtick_spacing' not in kwargs else kwargs['xtick_spacing']
	ytick_spacing	= None		if 'ytick_spacing' not in kwargs else kwargs['ytick_spacing']
	ax				= None		if 'ax' not in kwargs else kwargs['ax']
	boxAsIs			= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	hush			= True		if 'hush' not in kwargs else kwargs['hush']

	### clean data
	A = np.asarray(A, dtype=float)
	valid = ~np.isnan(A)
	A = A[valid]
	if weights is not None:
		weights = np.asarray(weights, dtype=float)
		weights = weights[valid]
	N = len(A)

	### determine whether plotting raw data
	plotData = plotBins or plotSteps or plotLine

	### ensure valid input
	if not (plotBins or plotSteps or plotLine or plotGauss or plotNorm or plotLogNorm):
		print("Flag: Skipping histogram plot - at least one plot type (bins, steps, line, gauss, normal, log normal) must be true.")
		return
	if weights is not None and any(weights<0):
		print("Warning: Skipping histogram plot - weights must be non-negative.")
		return
	if sigma_CI <= 0:
		print("Flag: Skipping histogram plot - confidence interval sigma must be positive.")
		return
	if (plotErrSR or plotErrBS) and not plotData:
		print("Flag: Removing histogram error bars - at least one data plot (bins, steps, line) must be true to plot error bars.")
		plotErrSR, plotErrBS = False, False
	if plotLogNorm and any(A<=0):
		print("Flag: Removing histogram log normal fit - data must be positive.")
		plotLogNorm = False
	if plotGaussErr and not plotGauss:
		print("Flag: Removing histogram Gaussian KDE error bars - cannot plot error bars without plotting fit.")
		plotGaussErr = False
	if plotNormErr and not plotNorm:
		print("Flag: Removing histogram normal fit error bars - cannot plot error bars without plotting fit.")
		plotNormErr = False
	if plotLogNormErr and not plotLogNorm:
		print("Flag: Removing histogram log normal error bars - cannot plot error bars without plotting fit.")
		plotLogNormErr = False

	### interpret input
	if isinstance(nbin, str) and nbin == 'auto':
		nbin = ars.optbins(A, 50)
	elif not ars.isinteger(nbin):
		print("Flag: Skipping histogram plot - number of histogram bins must be either 'auto' or integer.")
		return
	if isinstance(Alim_bin, str) and Alim_bin == 'auto':
		Alim_bin = [ min(A), max(A) ]
		if Alim_bin[0] == Alim_bin[1]:
			print("Flag: Skipping histogram plot - all values are the same.")
			return
	elif not ars.isarray(Alim_bin) or len(Alim_bin) != 2:
		print("Flag: Skipping histogram plot - variable limits must be either 'auto' or 2-element array.")
		return
	if isinstance(Alim_plot, str) and Alim_plot == 'auto':
		if plotBins:
			dAbin = (Alim_bin[1]-Alim_bin[0])/nbin
			Alim_plot = [ Alim_bin[0]-dAbin/2, Alim_bin[1]+dAbin/2 ]
		else:
			Alim_plot = Alim_bin
	elif not ars.isarray(Alim_plot) or len(Alim_plot) != 2:
		if Alim_plot is not None:
			print("Flag: Skipping histogram plot - variable limits must be None, 'auto', or 2-element array.")
			return
	if isinstance(Ylabel, str) and Ylabel == 'auto':
		if useDensity:
			Ylabel = "Density"
		else:
			Ylabel = "Count"
	if isinstance(Ylim, str) and Ylim == 'auto':
		Ylim = [0,0]
	elif ars.isnumber(Ylim):
		Ylim = [0,Ylim]
	elif not ars.isarray(Ylim) or len(Ylim) != 2:
		print("Flag: Skipping histogram plot - axis limits must be either 'auto', number, or 2-element array.")
	if isinstance(edgecolor, str) and edgecolor == 'auto':
		edgecolor = 'black'
		if plotSteps or plotLine or plotGauss or plotNorm or plotLogNorm:
			edgecolor = None
	if isinstance(errcolor, str) and errcolor == 'auto':
		errcolor = edgecolor if edgecolor is not None else color
	if isinstance(rng, str) and rng == 'auto':
		rng = np.random

	### check for unused labels
	if not plotGauss:
		if not (gauss_label is None or gauss_label == 'auto'):
			print("Flag: Unused label input for Gaussian KDE.")
		gauss_label = None
	if not plotNorm:
		if not (norm_label is None or norm_label == 'auto'):
			print("Flag: Unused label input for normal fit.")
		norm_label = None
	if not plotLogNorm:
		if not (logNorm_label is None or logNorm_label == 'auto'):
			print("Flag: Unused label input for log normal fit.")
		logNorm_label = None
	if not plotAvg:
		if not (avg_label is None or avg_label == 'auto'):
			print("Flag: Unused label input for average line.")
		avg_label = None
	if not plotMed:
		if not (med_label is None or med_label == 'auto'):
			print("Flag: Unused label input for median line.")
		med_label = None
	if not plotStd:
		if not (std_label is None or std_label == 'auto'):
			print("Flag: Unused label input for standard deviation lines.")
		std_label = None

	### interpret fit labels
	if gauss_label == 'auto':
		if label is not None:
			gauss_label = None if plotData else 'match'
		else:
			gauss_label = "Gaussian KDE" if plotData else None
	if norm_label == 'auto':
		if label is not None:
			norm_label = None if plotData else 'match'
		else:
			norm_label = "Normal Fit" if plotData else None
	if logNorm_label == 'auto':
		if label is not None:
			logNorm_label = None if plotData else 'match'
		else:
			logNorm_label = "Log Normal Fit" if plotData else None

	### interpret line labels
	if avg_label == 'auto':
		avg_label = f"$\\mu$"
	elif avg_label is not None:
		avg_label = "$\\mu_{\\mathrm{" + f"{avg_label}" + "}}$"
	if med_label == 'auto':
		med_label = f"$M$"
	elif med_label is not None:
		med_label = "$M_{\\mathrm{" + f"{med_label}" + "}}$"
	if std_label == 'auto':
		std_label = f"$\\sigma$"
	elif std_label is not None:
		std_label = "$\\sigma_{\\mathrm{" + f"{std_label}" + "}}$"

	### determine whether plotting legend
	legend = False
	if label or gauss_label or norm_label or logNorm_label or avg_label or med_label or std_label:
		legend = True

	### calculate histogram
	heights, edges = np.histogram(A, nbin, weights=weights, range=Alim_bin)
	centers = edges[:len(edges)-1] + 1/2*(edges[1]-edges[0])
	width_bin = (Alim_bin[1]-Alim_bin[0])/nbin

	### determine how much of the data is plotted
	area_plot = sum(heights)*width_bin
	if weights is not None:
		area_full = sum(weights)*width_bin
	else:
		area_full = N*width_bin

	### determine density scaling
	scale = area_plot if useDensity else 1

	### calculate statistics
	if plotAvg or plotStd:
		avg = np.mean(A)
	if plotMed:
		med = np.median(A)
	if plotStd:
		std = np.std(A)

	### assume weighted data is uncorrelated
	if weights is not None:
		assumeIID = True

	### calculate number of independent data points
	if plotErrSR or plotErrBS or plotGaussErr or plotNormErr or plotLogNormErr:
		if assumeIID:
			tau_int = 1
		else:
			tau_int = 1 + 2*ars.calcCorrTime(A, hush)
			if not hush and tau_int > 1:
				print(f"Using integrated correlation time estimate {tau_int:0.2f} for error bars.")

	### fit parameters
	npoint_fit = 100
	nbootstrap = 1000
	percentile_lower = norm.cdf(-sigma_CI)*100
	percentile_upper = norm.cdf(sigma_CI)*100

	### initialize label flag
	isDataLabeled = True if label is None else False

	### initialize figure
	ars.initFig(figLabel, Alabel, Ylabel, Alim_plot, None, title, ax, "Hist", boxAsIs=boxAsIs)

	### plot data as bins
	if plotBins:
		bars = plt.bar(centers, heights/scale, width_bin, color=color, alpha=alpha)
		plt.bar(centers, heights/scale, width_bin, facecolor='none', edgecolor=edgecolor, alpha=edgealpha)
		color = mcolors.to_rgb(bars[0].get_facecolor())
		if not isDataLabeled:
			bars[0].set_label(label)
			isDataLabeled = True

	### plot data as steps
	if plotSteps:
		bars = plt.hist(A, nbin, weights=weights, range=Alim_bin, density=useDensity, color=color, linewidth=2, histtype='step')[2]
		color = mcolors.to_rgb(bars[0].get_edgecolor())
		if not isDataLabeled:
			bars[0].set_label(label)
			isDataLabeled = True

	### plot data as line
	if plotLine:
		line = plt.plot(centers, heights/scale, color=color, linewidth=2)[0]
		color = mcolors.to_rgb(line.get_color())
		if not isDataLabeled:
			line.set_label(label)
			isDataLabeled = True

	### square root error bars on data
	if plotErrSR:
		Y_err = np.sqrt(tau_int*heights)
		plt.errorbar(centers, heights/scale, Y_err/scale, fmt='none', linewidth=1, color=errcolor, alpha=alpha)

	### bootstrap error bars on data
	if plotErrBS:
		boot = np.zeros((nbootstrap, nbin))
		probs = weights / np.sum(weights) if weights is not None else None
		for b in range(nbootstrap):
			idxs = rng.choice(N, size=N, replace=True, p=probs)
			boot[b] = np.histogram(A[idxs], nbin, range=Alim_bin)[0]
		heights_lower = np.percentile(boot, percentile_lower, axis=0)
		heights_upper = np.percentile(boot, percentile_upper, axis=0)
		heights_err = np.vstack((heights-heights_lower, heights_upper-heights))
		heights_err *= np.sqrt(tau_int)
		plt.errorbar(centers, heights/scale, heights_err/scale, fmt='none', linewidth=1, color=errcolor, alpha=alpha)

	### gaussian kernel-density estimate
	if plotGauss:
		X = np.linspace(Alim_bin[0], Alim_bin[1], npoint_fit)
		Y = gaussian_kde(A, weights=weights)(X)*area_full
		curve = plt.plot(X, Y/scale, color=color, linewidth=2)[0]
		color = mcolors.to_rgb(curve.get_color())
		if gauss_color != 'match':
			curve.set_color(gauss_color)
		if gauss_label == 'match':
			if not isDataLabeled:
				curve.set_label(label)
				isDataLabeled = True
		elif gauss_label is not None:
			curve.set_label(gauss_label)

		### gaussian KDE error
		if plotGaussErr:
			boot = np.zeros((nbootstrap, npoint_fit))
			probs = weights / np.sum(weights) if weights is not None else None
			for b in range(nbootstrap):
				idxs = rng.choice(N, size=N, replace=True, p=probs)
				boot[b] = gaussian_kde(A[idxs])(X)*area_full
			Y_lower = np.percentile(boot, percentile_lower, axis=0)
			Y_upper = np.percentile(boot, percentile_upper, axis=0)
			Y_lower = Y - (Y-Y_lower)*np.sqrt(tau_int)
			Y_upper = Y + (Y_upper-Y)*np.sqrt(tau_int)
			patch = plt.fill_between(X, Y_lower/scale, Y_upper/scale, color=color, alpha=0.2, linewidth=0)
			if gauss_color != 'match':
				patch.set_color(gauss_color)

	### normal fit
	if plotNorm:
		mu, sigma = ars.calcNormStats(A, weights)
		X = np.linspace(Alim_bin[0], Alim_bin[1], npoint_fit)
		Y = norm.pdf(X, loc=mu, scale=sigma)*area_full
		curve = plt.plot(X, Y/scale, color=color, linewidth=2)[0]
		color = mcolors.to_rgb(curve.get_color())
		if norm_color != 'match':
			curve.set_color(norm_color)
		if norm_label == 'match':
			if not isDataLabeled:
				curve.set_label(label)
				isDataLabeled = True
		elif norm_label is not None:
			curve.set_label(norm_label)

		### normal fit error
		if plotNormErr:
			probs = weights / np.sum(weights) if weights is not None else None
			boot = np.zeros((nbootstrap, npoint_fit))
			for b in range(nbootstrap):
				idxs = rng.choice(N, size=N, replace=True, p=probs)
				mu, sigma = ars.calcNormStats(A[idxs])
				boot[b] = norm.pdf(X, loc=mu, scale=sigma)*area_full
			Y_lower = np.percentile(boot, percentile_lower, axis=0)
			Y_upper = np.percentile(boot, percentile_upper, axis=0)
			Y_lower = Y - (Y-Y_lower)*np.sqrt(tau_int)
			Y_upper = Y + (Y_upper-Y)*np.sqrt(tau_int)
			patch = plt.fill_between(X, Y_lower/scale, Y_upper/scale, color=color, alpha=0.2, linewidth=0)
			if norm_color != 'match':
				patch.set_color(norm_color)

	### log normal fit
	if plotLogNorm:
		logA = np.log(A)
		mu, sigma = ars.calcNormStats(logA, weights)
		X = np.linspace(Alim_bin[0], Alim_bin[1], npoint_fit)
		Y = lognorm.pdf(X, s=sigma, scale=np.exp(mu))*area_full
		curve = plt.plot(X, Y/scale, color=color, linewidth=2)[0]
		color = mcolors.to_rgb(curve.get_color())
		if logNorm_color != 'match':
			curve.set_color(logNorm_color)
		if logNorm_label == 'match':
			if not isDataLabeled:
				curve.set_label(label)
				isDataLabeled = True
		elif logNorm_label is not None:
			curve.set_label(logNorm_label)

		### log normal fit error
		if plotLogNormErr:
			probs = weights / np.sum(weights) if weights is not None else None
			boot = np.zeros((nbootstrap, npoint_fit))
			for b in range(nbootstrap):
				idxs = rng.choice(N, size=N, replace=True, p=probs)
				mu, sigma = ars.calcNormStats(logA[idxs])
				boot[b] = lognorm.pdf(X, s=sigma, scale=np.exp(mu))*area_full
			Y_lower = np.percentile(boot, percentile_lower, axis=0)
			Y_upper = np.percentile(boot, percentile_upper, axis=0)
			Y_lower = Y - (Y-Y_lower)*np.sqrt(tau_int)
			Y_upper = Y + (Y_upper-Y)*np.sqrt(tau_int)
			patch = plt.fill_between(X, Y_lower/scale, Y_upper/scale, color=color, alpha=0.2, linewidth=0)
			if logNorm_color != 'match':
				patch.set_color(logNorm_color)

	### average line
	if plotAvg:
		line = plt.axvline(avg, linestyle='--', linewidth=2)
		if avg_color == 'match':
			line.set_color(color)
		else:
			line.set_color(avg_color)
		if avg_label is not None:
			line.set_label(f"{avg_label} = {avg:0.{avg_precision}f}")

	### median line
	if plotMed:
		line = plt.axvline(med, linestyle='-.', linewidth=2)
		if med_color == 'match':
			line.set_color(color)
		else:
			line.set_color(med_color)
		if med_label is not None:
			line.set_label(f"{med_label} = {med:0.{med_precision}f}")

	### standard deviation lines
	if plotStd:
		line = plt.axvline(avg+std, linestyle=':', linewidth=2)
		if std_color == 'match':
			line.set_color(color)
		else:
			line.set_color(std_color)
		line = plt.axvline(avg-std, linestyle=':', linewidth=2)
		if std_color == 'match':
			line.set_color(color)
		else:
			line.set_color(std_color)
		if std_label is not None:
			line.set_label(f"{std_label} = {std:0.{std_precision}f}")

	### set y-axis limits
	if Ylim is not None:
		plt.ylim(bottom=Ylim[0], auto=True)
		if Ylim[1] != 0:
			plt.ylim(top=Ylim[1])

	### set tick spacing
	if xtick_spacing is not None:
		plt.gca().xaxis.set_major_locator(plt.MultipleLocator(xtick_spacing))
	if ytick_spacing is not None:
		plt.gca().yaxis.set_major_locator(plt.MultipleLocator(ytick_spacing))

	### create legend
	if legend:
		plt.legend()

	### result
	return centers, heights


### plot a nice 2D histogram
def plotHist2D(A, B, figLabel='auto', Alabel=None, Blabel=None, nbin='auto', Alim_bin='auto', Blim_bin='auto', Alim_plot='auto', Blim_plot='auto', title=None, **kwargs):

	### additional keyword args
	useDensity	= False		if 'useDensity' not in kwargs else kwargs['useDensity']
	boxAsIs		= False		if 'boxAsIs' not in kwargs else kwargs['boxAsIs']
	ax			= None		if 'ax' not in kwargs else kwargs['ax']

	### clean data
	A = np.asarray(A, dtype=float)
	A = A[~np.isnan(A)]
	B = np.asarray(B, dtype=float)
	B = B[~np.isnan(B)]

	### interpret input
	if isinstance(nbin, str) and nbin == 'auto':
		nbin = ars.optbins(A, 50)
	elif not ars.isinteger(nbin):
		print("Flag: Skipping histogram plot - number of histogram bins must be either 'auto' or integer.")
		return
	if isinstance(Alim_bin, str) and Alim_bin == 'auto':
		Alim_bin = [ min(A), max(A) ]
		if Alim_bin[0] == Alim_bin[1]:
			print("Flag: Skipping histogram plot - all values are the same.")
			return
	elif not ars.isarray(Alim_bin) or len(Alim_bin) != 2:
		print("Flag: Skipping histogram plot - variable limits must be either 'auto' or 2-element array.")
		return
	if isinstance(Blim_bin, str) and Blim_bin == 'auto':
		Blim_bin = [ min(B), max(B) ]
		if Blim_bin[0] == Blim_bin[1]:
			print("Flag: Skipping histogram plot - all values are the same.")
			return
	elif not ars.isarray(Blim_bin) or len(Blim_bin) != 2:
		print("Flag: Skipping histogram plot - variable limits must be either 'auto' or 2-element array.")
		return
	if isinstance(Alim_plot, str) and Alim_plot == 'auto':
		dAbin = (Alim_bin[1]-Alim_bin[0])/nbin
		Alim_plot = [ Alim_bin[0], Alim_bin[1] ]
	elif not ars.isarray(Alim_plot) or len(Alim_plot) != 2:
		if Alim_plot is not None:
			print("Flag: Skipping histogram plot - variable limits must be None, 'auto', or 2-element array.")
			return
	if isinstance(Blim_plot, str) and Blim_plot == 'auto':
		dBbin = (Blim_bin[1]-Blim_bin[0])/nbin
		Blim_plot = [ Blim_bin[0], Blim_bin[1] ]
	elif not ars.isarray(Blim_plot) or len(Blim_plot) != 2:
		if Blim_plot is not None:
			print("Flag: Skipping histogram plot - variable limits must be None, 'auto', or 2-element array.")
			return

	### initialize figure
	ars.initFig(figLabel, Alabel, Blabel, Alim_plot, Blim_plot, title, ax, "Hist2D", boxAsIs=boxAsIs)

	### plot histogram
	plt.hist2d(A, B, nbin, range=[Alim_bin,Blim_bin], density=useDensity)


### plot umbrella sampling histograms and PMF
def plotUS(OPs_eq, weights, OPs_ts, OPs_wham, PMF, PMF_err, nbin='auto', OPlabel="Order Parameter", titlePrefix=None, figLabelPrefix=None, **kwargs):

	### additional keyword args
	useOxUnits			= False		if 'useOxUnits' not in kwargs else kwargs['useOxUnits']
	insideLegend		= False		if 'insideLegend' not in kwargs else kwargs['insideLegend']
	plotPMFasHist		= False		if 'plotPMFasHist' not in kwargs else kwargs['plotPMFasHist']
	OP_precision		= 1			if 'OP_precision' not in kwargs else kwargs['OP_precision']
	weight_precision	= 1			if 'weight_precision' not in kwargs else kwargs['weight_precision']

	### interpret input
	autoBin = False
	if isinstance(nbin, str) and nbin == 'auto':
		autoBin = True
	elif not ars.isinteger(nbin):
		print("Flag: Skipping US plot - number of histogram bins must be either 'auto' or integer.")
		return

	### adjust to oxDNA units (assuming nm and kcal)
	if useOxUnits:
		OPs_eq = np.asarray(OPs_eq)*nm2ox
		weights = np.asarray(weights)*kcal2ox
		OPs_ts = [np.asarray(x)*nm2ox for x in OPs_ts]
		OPs_wham = np.asarray(OPs_wham)*nm2ox

	### prepare labels
	titleHist = "US Histograms"
	titlePMF = "Free Energy"
	if titlePrefix is not None:
		titleHist = titlePrefix + " " + titleHist
		titlePMF = titlePrefix + " " + titlePMF
	figLabelHist = "US Hist"
	figLabelPMF = "PMF"
	if figLabelPrefix is not None:
		figLabelHist = f"{figLabelPrefix} {figLabelHist}"
		figLabelPMF = f"{figLabelPrefix} {figLabelPMF}"

	### plot histograms
	ars.initFig(figLabelHist, OPlabel, title=titleHist)
	for i in range(len(OPs_eq)):
		if autoBin == True:
			nbin = ars.optbins(OPs_ts[i], 50)
		label = f"$OP={OPs_eq[i]:0.{OP_precision}f}$, $w={weights[i]:0.{weight_precision}f}$"
		ars.plotHist(OPs_ts[i], figLabelHist, nbin=nbin, Alim_plot=None, alpha=0.4, useDensity=True, plotGauss=True, label=label)
	if not insideLegend:
		plt.legend(loc='center left', bbox_to_anchor=(1,0.5))
	else:
		plt.legend(loc='best')

	### plot PMF
	ars.initFig(figLabelPMF, OPlabel, 'PMF [kcal/mol]', title=titlePMF)
	ars.plotLine(OPs_wham, PMF, figLabelPMF, E=PMF_err, color='purple')
	plt.title(titlePMF)


### plot mean squared displacement
def calcMSD(points, dbox3=None, dt_per_frame=1, nbin=10, getData=False, getNdim=False):

	### diffusion of single value
	if len(points.shape) == 1:
		ndim = 1
		def getCOM(point):
			return point

	### diffusion of single bead
	if len(points.shape) == 2:
		ndim = points.shape[1]
		def getCOM(point):
			return point

	### diffusion of cluster of beads 
	elif len(points.shape) == 3:
		ndim = points.shape[2]
		if dbox3 is not None:
			def getCOM(points):
				return ars.calcCOM(points,dbox3)
		else:
			def getCOM(points):
				return np.mean(points,axis=0)

	### calculate MSD
	nstep = int(points.shape[0])
	nstep_bin = int(np.floor(nstep/nbin))
	if nstep_bin < 2:
		print("Error: Cannot calculate MSD - too few steps per MSD bin.\n")
		sys.exit(1)
	time = np.linspace(0, (nstep_bin-1)*dt_per_frame, nstep_bin)
	dis2 = np.zeros((nstep_bin, nbin))
	for q in range(nbin):
		com0 = getCOM(points[q*nstep_bin])
		com_prev = com0
		pbc = np.zeros(3)
		for i in range(1, nstep_bin):
			com = getCOM(points[q*nstep_bin+i])
			if dbox3 is not None:
				pbc += dbox3 * np.round((com - com_prev) / dbox3)
			dis2[i,q] += np.sum((com - pbc - com0)**2)
			com_prev = com
	MSD = np.mean(dis2, axis=1)
	slope = linregress(time, MSD)[0]
	D = slope/(2*ndim)

	### result
	output = [ D ]
	if getData: output.append(time)
	if getData: output.append(dis2)
	if getData: output.append(MSD)
	if getNdim: output.append(ndim)
	if len(output) == 1: output = output[0]
	return output


### plot mean squared displacement
def plotMSD(points, dbox3=None, dt_per_frame=1, nbin=10, figLabel="MSD", Xlabel=None, Ylabel=None, title=None):

	### do the calculation
	D, time, dis2, MSD, ndim = calcMSD(points, dbox3, dt_per_frame, nbin, getData=True, getNdim=True)

	### plot MSD
	plt.figure(figLabel)
	plt.plot(time, MSD)
	plt.plot(time, D*2*ndim*time)
	for q in range(min(nbin,10)):
		plt.plot(time, dis2[:,q], 'black', alpha=0.2)
	plt.xlabel(Xlabel)
	plt.ylabel(Ylabel)
	plt.legend(["Simulation","Linear Fit"], loc='upper left')
	plt.title(title)
	return D


### read file from lammps bond_write command, plot the energy and force
def plotBondWrite(bondWriteFile):

	### initialize
	lengths = []
	energies = []
	forces = []
		
	### open file, skip header
	ars.checkFileExist(bondWriteFile,"bond write")
	with open(bondWriteFile, 'r') as f:
		for line in range(5):
			next(f)
		
		### read the table
		for line in f:
			values = line.strip().split()
			if len(values) >= 2:
				lengths.append(float(values[1]))
				energies.append(float(values[2]))
				forces.append(float(values[3]))

	### plot setup
	fig, ax1 = plt.subplots()
	ax2 = ax1.twinx()
	plt.title('Tabulated Bond')

	### energy plot
	color1 = 'tab:blue'
	ax1.set_xlabel('Length')
	ax1.set_ylabel('Energy', color=color1)
	ax1.plot(lengths, energies, color=color1)
	ax1.tick_params(axis='y', labelcolor=color1)

	### force plot
	color2 = 'tab:purple'
	ax2.set_ylabel('Force', color=color2)
	ax2.plot(lengths, forces, color=color2)
	ax2.tick_params(axis='y', labelcolor=color2)


################################################################################
### Calculations

### shift trajectory, placing the given point at the center, optionally unwrapping molecules at boundary
def centerPointsMolecule(points, molecules, dbox3s, center=1, unwrap=True, report=True, excludeDummy=False):

	### notes
	# as the notation suggests, the indices contained in molecules must start at 1.
	# particles located perfectly at the origin are assumed to be dummy, and are thus
	  # not included in the center of mass calculation.

	### add time dimension to single frames
	points, ndim_add = ars.padDims(points,3)

	### get counts
	nstep = points.shape[0]
	npoint = points.shape[1]
	nmolecule = int(max(molecules))

	### interpret input
	if ars.isnumber(dbox3s):
		dbox3s = np.ones(nstep)*dbox3s
	elif ars.isarray(dbox3s) and ars.isnumber(dbox3s[0]) and len(dbox3s) == 3:
		dbox3s = np.ones((nstep,3))*dbox3s
	elif not ars.isarray(dbox3s) or len(dbox3s) != nstep or not ars.isarray(dbox3s[0]) or len(dbox3s[0]) != 3:
		print("Error: Cannot center points - dbox3s must be number, nstep-element array, or nstep x 3 array.\n")
		sys.exit(1)
	if len(molecules) < npoint:
		print("Error: Cannot center points - molecules must be npoint-element array.\n")
		sys.exit(1)
	elif len(molecules) > npoint:
		print("Warning: Molecules array has too many values, only using the first npoint values.")
		molecules = molecules[:npoint]

	### sort points by molecule
	points_moleculed = ars.sortPointsByMolecule(points, molecules)

	### initialize
	molecule_coms = np.zeros((nmolecule,3))
	points_centered = np.zeros((nstep,npoint,3))

	### loop over steps
	if report: ars.initStatusBar("Centering")
	for i in range(nstep):

		### calculate molecule coms
		for j in range(nmolecule):
			if ars.checkAnyDummy(points_moleculed[j][i]):
				if not excludeDummy:
					print("Warning: Potential dummy beads detected.")
				elif not checkAllDummy(points_moleculed[j][i]):
					print("Error: Molecule contains mixed dummy and activated beads.\n")
					sys.exit(1)
			molecule_coms[j] = ars.calcCOM(points_moleculed[j][i], dbox3s[i], excludeDummy)

		### set centering point
		if center == 'none':
			com = np.zeros(3)
		elif center == 'com' or center == 'com_points' or center == 'com_beads' or center == 'com_bases':
			com = ars.calcCOM(points[i], dbox3s[i], excludeDummy)
		elif center == 'com_molecules' or center == 'com_clusters':
			com = ars.calcCOM(molecule_coms, dbox3s[i], excludeDummy)
		elif ars.isinteger(center) and center <= nmolecule:
			com = molecule_coms[center-1]
		else:
			print("Error: Cannot center points - center must be either 'none', 'com', 'com_molecules', or integer <= nmolecule.\n")
			sys.exit(1)

		### center the points
		per_point_coms = molecule_coms[molecules-1]
		dummy = np.all(per_point_coms == 0, axis=1)
		points_centered[i,~dummy] = ars.applyPBC(points[i,~dummy] - com, dbox3s[i])

		### unwrap molecules at boundary
		if unwrap:
			molecule_coms_centered = np.zeros((nmolecule,3))
			for j in range(nmolecule):
				if not all(molecule_coms[j]==0):
					molecule_coms_centered[j] = ars.applyPBC(molecule_coms[j]-com, dbox3s[i])
			refs = molecule_coms_centered[molecules-1]
			points_centered[i] = refs + ars.applyPBC(points_centered[i]-refs, dbox3s[i])

		### progress updates
		if report: ars.updateStatusBar(i,nstep)

	### remove time dimension from single frames
	points_centered = ars.trimDims(points_centered, ndim_add)

	### result
	return points_centered


### shift trajectory, placing com of all beads at the center
def centerPointsBead(points, dbox3s, report=True, excludeDummy=False):

	### add time dimension to single frames
	points, ndim_add = ars.padDims(points,3)

	### get counts
	nstep = points.shape[0]
	npoint = points.shape[1]

	### interpret input
	if ars.isnumber(dbox3s):
		dbox3s = np.ones(nstep)*dbox3s
	elif ars.isarray(dbox3s) and ars.isnumber(dbox3s[0]) and len(dbox3s) == 3:
		dbox3s = np.ones((nstep,3))*dbox3s
	elif not ars.isarray(dbox3s) or len(dbox3s) != nstep or not ars.isarray(dbox3s[0]) or len(dbox3s[0]) != 3:
		print("Error: Cannot center points - dbox3s must be number, nstep-element array, or nstep x 3 array.\n")
		sys.exit(1)

	### center points
	if report: ars.initStatusBar("Centering")
	points_centered = np.zeros((nstep,npoint,3))
	for i in range(nstep):
		com = ars.calcCOM(points[i], dbox3s[i], excludeDummy)
		active = ~np.all(points[i] == 0, axis=1)
		points_centered[i, active] = ars.applyPBC(points[i, active] - com, dbox3s[i])
		if report: ars.updateStatusBar(i,nstep)

	### remove time dimension from single frames
	points_centered = ars.trimDims(points_centered, ndim_add)

	### result
	return points_centered


### calculate center of mass for trajectory
def calcCOMs(points, dbox3):
	nstep = points.shape[0]
	nbead = points.shape[1]
	coms = np.zeros((nstep,3))
	for i in range(nstep):
		coms[i] = ars.calcCOM(points[i],dbox3)
	return coms


### calculate center of mass, using method from Bai and Breen 2008
def calcCOM(r, dbox3, excludeDummy=False):
	if excludeDummy and len(r.shape)>1: r = r[~np.all(r==0, axis=1)]
	xi_bar = np.mean( np.cos(2*np.pi*(r/dbox3+1/2)), axis=0 )
	zeta_bar = np.mean( np.sin(2*np.pi*(r/dbox3+1/2)), axis=0 )
	theta_bar = np.arctan2(-zeta_bar, -xi_bar) + np.pi
	r_ref = dbox3*(theta_bar/(2*np.pi)-1/2)
	com = r_ref + np.mean( ars.applyPBC(r-r_ref, dbox3), axis=0 )
	return com


### use wham to calculate PMF
def calcPMF(OPs_eq, weights, OPs_ts, nbin, bin_padding=0, T=300, tsFold="timeseries/", whamMetaFile="wham_metadata.txt", whamOutFile="wham_output.txt", assumeIID=False, hush=True):

	### notes
	# the weights need to be in kcal/mol*{op unit}^2.
	# the output PMF are in kcal/mol.
	# autocorrelation is used to calculate the correlation time (used for error bars).

	### interpret input
	if ars.isnumber(bin_padding):
		bin_padding = [bin_padding,bin_padding]
	elif not ars.isarray(bin_padding) or len(bin_padding) != 2:
		print("Error: Bin padding must be number or 2-element array.")
		sys.exit(1)

	### prepare timeseries file names
	ars.createEmptyFold(tsFold)

	### loop over simulations
	print("Writing timeseries files...")
	nsim = len(OPs_eq)
	for i in range(nsim):
		nstep = len(OPs_ts[i])

		### write sep timeseries file
		tsFile = tsFold + f"ts_sim{i:02}.txt"
		with open(tsFile, 'w') as f:
			for j in range(nstep):
				f.write(f"{j} {OPs_ts[i][j]}\n")

	### write wham metadata file
	print("Writing metadata file...")
	with open(whamMetaFile, 'w') as f:
		for i in range(nsim):
			tsFile = tsFold + f"ts_sim{i:02}.txt"
			tau_int = 1
			if not assumeIID:
				tau_int += 2*ars.calcCorrTime(OPs_ts[i])
			f.write(f"{tsFile} {OPs_eq[i]} {weights[i]} {tau_int:.2f}\n")

	### wham parameters (not expected to change)
	tol_wham = 0.001
	ntrial_MC_wham = 10

	### set wham bin limits
	bin_min = round(min(OPs_eq)-bin_padding[0],8)
	bin_max = round(max(OPs_eq)+bin_padding[1],8)

	### run wham (from Grossfield)
	result = subprocess.run(["/Users/dduke/.local/bin/wham", str(bin_min), str(bin_max), str(nbin), str(tol_wham), str(T), "0", whamMetaFile, whamOutFile, str(ntrial_MC_wham), "37"], capture_output=hush)
	if not hush: print()

	### check for failure
	if result.returncode != 0:
		print("WHAM failed, with the following output:\n")
		print(result.stdout.decode("utf-8"))
		sys.exit(1)

	### read wham output, return
	print("WHAM! ...converged.\n")
	OPs_wham, PMF, PMF_err = ars.readWham(whamOutFile, nbin)
	return OPs_wham, PMF, PMF_err


### use wham to calculate PMF (in 2D)
def calcPMF2D(OP1s_eq, OP2s_eq, w1s, w2s, OP1s_ts, OP2s_ts, nbin, bin_padding=[0,0], T=300, tsFold="timeseries/", whamMetaFile="wham_metadata.txt", whamOutFile="wham_output.txt", assumeIID=False, hush=True):

	### notes
	# the weights need to be in kcal/mol*{op unit}^2.
	# the output PMF are in kcal/mol.
	# autocorrelation is used to calculate the correlation time (used for error bars).

	### interpret input
	if ars.isnumber(nbin):
		nbin = [nbin,nbin]
	elif not ars.isarray(nbin) or len(nbin) != 2:
		print("Error: Bin padding must be number or 2-element array.")
		sys.exit(1)
	if ars.isnumber(bin_padding):
		bin_padding = [bin_padding,bin_padding,bin_padding,bin_padding]
	elif ars.isarray(bin_padding) and len(bin_padding) == 2:
		bin_padding = [bin_padding[0],bin_padding[0],bin_padding[1],bin_padding[1]]
	elif not ars.isarray(bin_padding) or len(bin_padding) != 4:
		print("Error: Bin padding must be number, 2-element array, or 4-element array.")
		sys.exit(1)

	### prepare timeseries file names
	ars.createEmptyFold(tsFold)

	### loop over simulations
	print("Writing timeseries files...")
	nsim = len(OP1s_eq)
	for i in range(nsim):
		nstep = len(OP1s_ts[i])

		### write sep timeseries file
		tsFile = tsFold + f"ts_sim{i:03}.txt"
		with open(tsFile, 'w') as f:
			for j in range(nstep):
				f.write(f"{j} {OP1s_ts[i][j]} {OP2s_ts[i][j]}\n")

	### write wham metadata file
	print("Writing metadata file...")
	with open(whamMetaFile, 'w') as f:
		for i in range(nsim):
			tsFile = tsFold + f"ts_sim{i:03}.txt"
			f.write(f"{tsFile} {OP1s_eq[i]} {OP2s_eq[i]} {w1s[i]} {w2s[i]}\n")

	### wham parameters (not expected to change)
	tol_wham = 0.001

	### set wham bin limits
	bin_min_x = round(min(OP1s_eq)-bin_padding[0],8)
	bin_max_x = round(max(OP1s_eq)+bin_padding[1],8)
	bin_min_y = round(min(OP2s_eq)-bin_padding[2],8)
	bin_max_y = round(max(OP2s_eq)+bin_padding[3],8)

	### run wham (from Grossfield)
	result = subprocess.run(["/Users/dduke/.local/bin/wham-2d", "Px=0", str(bin_min_x), str(bin_max_x), str(nbin[0]), "Py=0", str(bin_min_y), str(bin_max_y), str(nbin[1]), str(tol_wham), str(T), "0", whamMetaFile, whamOutFile, "1"], capture_output=hush);
	if not hush: print()

	### check for failure
	if result.returncode != 0:
		print("WHAM failed, with the following output:\n")
		print(result.stdout.decode("utf-8"))
		sys.exit(1)

	### read wham output, return
	print("WHAM! ...converged.\n")
	OP1s_wham, OP2s_wham, PMF = ars.readWham2D(whamOutFile, nbin)
	return OP1s_wham, OP2s_wham, PMF


### calculate unbiased frame weights from umbrella sampling (binless wham, aka mbar)
def calcWeightsUS(OPs_eq, weights, OPs_ts, T=300, f_init=None, getFreeEnergies=False, tol=1E-8, maxiter=100000):

	### notes
	# the weights need to be in kcal/mol*{op unit}^2, with bias 0.5*weight*(OP-OP_eq)^2 (same as wham).
	# the bias depends only on the OP, so the frame weights unbias any quantity measured on the same frames.
	# the frame weights are returned per simulation, and they sum to 1 over all simulations.
	# the simulation free energies (in kT) can be returned to warm start later calls.

	### setup
	kT = ars.kB_kcal*T
	nsim = len(OPs_eq)
	N = np.array([len(x) for x in OPs_ts])
	OPs = np.concatenate(OPs_ts)
	U = 0.5*np.asarray(weights)[None,:]*(OPs[:,None]-np.asarray(OPs_eq)[None,:])**2/kT
	f = np.zeros(nsim) if f_init is None else np.array(f_init, dtype=float)

	### convex objective (minimum gives simulation free energies)
	def objective(f):
		logD = logsumexp(np.log(N)[None,:] + f[None,:] - U, axis=1)
		return np.sum(logD) - np.dot(N, f), logD

	### newton iteration, with backtracking
	g, logD = objective(f)
	converged = False
	for it in range(maxiter):
		P = np.exp(np.log(N)[None,:] + f[None,:] - U - logD[:,None])
		grad = P.sum(0) - N
		hess = np.diag(P.sum(0)) - P.T @ P
		df = np.zeros(nsim)
		df[1:] = -np.linalg.solve(hess[1:,1:], grad[1:])
		step = 1
		while True:
			g_new, logD_new = objective(f + step*df)
			if g_new <= g or step < 1E-8:
				break
			step /= 2
		f += step*df
		g, logD = g_new, logD_new
		if np.max(abs(step*df)) < tol:
			converged = True
			break
	if not converged:
		print("Warning: Frame weight calculation did not converge.\n")

	### normalize, split by simulation
	logw = -logsumexp(np.log(N)[None,:] + f[None,:] - U, axis=1)
	wts = np.exp(logw - logsumexp(logw))
	wts = np.split(wts, np.cumsum(N)[:-1])
	if getFreeEnergies:
		return wts, f
	return wts


### calculate free energy of any quantity from umbrella sampling (by reweighting frames)
def calcFreeEnergyUS(OPs_eq, weights, OPs_ts, As_ts, bin_width, T=300, nboot=100, rng=np.random):

	### notes
	# the quantity of interest (As_ts) must have the same shape as the OP timeseries (OPs_ts).
	# the bins span the full range of the quantity, aligned to multiples of the bin width.
	# error bars come from block bootstrapping each simulation, with block length set by the OP correlation time.
	# the output free energies are in kcal/mol, with the minimum set to zero.

	### setup
	kT = ars.kB_kcal*T
	nsim = len(OPs_eq)
	A_all = np.concatenate(As_ts)
	bin_min = np.floor(min(A_all)/bin_width)*bin_width
	bin_max = np.ceil(max(A_all)/bin_width)*bin_width
	bin_edges = np.arange(bin_min, bin_max+bin_width/2, bin_width)
	bins = (bin_edges[1:]+bin_edges[:-1])/2

	### free energy from weighted histogram
	def calcF(As, wts):
		h = np.histogram(As, bin_edges, weights=wts)[0]
		F = np.full(len(bins), np.nan)
		F[h>0] = -kT*np.log(h[h>0])
		return F - np.nanmin(F)

	### calculate free energy
	wts, f = calcWeightsUS(OPs_eq, weights, OPs_ts, T, getFreeEnergies=True)
	F = calcF(A_all, np.concatenate(wts))

	### block bootstrap error bars
	print("Bootstrapping free energy...")
	block_lens = [ int(np.ceil(1+2*ars.calcCorrTime(OPs_ts[i], hush=True))) for i in range(nsim) ]
	F_boot = np.zeros((nboot, len(bins)))
	for b in range(nboot):
		OPs_boot = [None]*nsim
		As_boot = [None]*nsim
		for i in range(nsim):
			n = len(OPs_ts[i])
			L = block_lens[i]
			starts = (rng.random(int(np.ceil(n/L)))*(n-L+1)).astype(int)
			idx = (starts[:,None] + np.arange(L)[None,:]).ravel()[:n]
			OPs_boot[i] = np.asarray(OPs_ts[i])[idx]
			As_boot[i] = np.asarray(As_ts[i])[idx]
		wts_boot = calcWeightsUS(OPs_eq, weights, OPs_boot, T, f_init=f)
		F_boot[b] = calcF(np.concatenate(As_boot), np.concatenate(wts_boot))
	F_err = np.nanstd(F_boot, axis=0)

	### results
	return bins, F, F_err


### invert histogram to get free energy landscape
def calcFreeEnergyFromDist(A, nbin='auto', Alim_bin='auto', T=300, zero='min'):

	### interpret input
	if isinstance(nbin, str) and nbin == 'auto':
		nbin = ars.optbins(A,50)
	elif not ars.isinteger(nbin):
		print("Error: Cannot calculate free energy - number of histogram bins must be either 'auto' or integer.\n")
		sys.exit(1)
	if isinstance(Alim_bin, str) and Alim_bin == 'auto':
		Alim_bin = [ min(A), max(A) ]
		if Alim_bin[0] == Alim_bin[1]:
			print("Flag: Cannot calculate free energy - all values are the same.")
			return
	elif not ars.isarray(Alim_bin) or len(Alim_bin) != 2:
		print("Error: Cannot calculate free energy - variable limits must be either 'auto' or 2-element array.\n")
		sys.exit(1)
	if zero != 'min' and zero != 'max':
		print("Error: Cannot calculate PMF - zero must be either 'min' or 'max'.\n")
		sys.exit(1)

	### boltzmann constant in kcal/mol
	kT = ars.kB_kcal*T

	### calcualte PMF
	counts, bin_edges = np.histogram(A, nbin, range=Alim_bin)
	bins = np.ones(nbin)
	PMF = np.full(nbin,np.nan)
	for i in range(nbin):
		bins[i] = (bin_edges[i]+bin_edges[i+1])/2
		if counts[i] != 0:
			PMF[i] = -kT*np.log(counts[i])
	if zero == 'min':
		PMF -= np.nanmin(PMF)
	elif zero == 'max':
		PMF -= np.nanmax(PMF)

	### results
	return bins, PMF


### use MC to explore free energy landscape
def calcDistFromFreeEnergy(x, F, x0, dx_max, nstep, T=300, rng=np.random, interp='linear'):

	### order by x array
	order = np.argsort(x)
	x = x[order]
	F = F[order]

	### interpret input
	if interp not in ['linear','step']:
		print("Error: Unknown interpolation type.\n")
		sys.exit(1)

	### constants
	nstep = int(nstep)
	kT = ars.kB_kcal*T

	### prepare interpolation
	if interp == 'step':
		func_interp = interp1d(x, F, kind='nearest')

	### initialize
	xs = np.zeros(nstep)
	xs[0] = x0

	### first interpolation
	if interp == 'linear':
		F_current = np.interp(x0, x, F)
	elif interp == 'step':
		F_current = func_interp(x0)

	### simulate
	for i in range(nstep-1):
		x_propose = xs[i] + dx_max*(2*rng.random()-1)

		### check bounds
		if x_propose < x[0] or x_propose > x[-1]:
			xs[i+1] = xs[i]
			continue

		### interpolate
		if interp == 'linear':
			F_propose = np.interp(x_propose, x, F)
		elif interp == 'step':
			F_propose = func_interp(x_propose)

		### Metropolis
		if F_propose < F_current or np.exp(-(F_propose-F_current)/kT) > rng.random():
			xs[i+1] = x_propose
			F_current = F_propose
		else:
			xs[i+1] = xs[i]

	### result
	return xs


### calculate emperical cumulative distribution function (from data)
def calcECDF(A):
    A = np.sort(A)
    n = len(A)
    CP = np.arange(1,n+1)/n
    return A, CP


### calculate cumulative probability from given free energy (assuming stepwise interpolation)
def calcECDFfromFreeEnergy(F, T=300):
	kT = ars.kB_kcal*T
	F = np.asarray(F, dtype=float)
	F = F - np.nanmin(F)
	p = np.exp(-F/kT)
	p[0] /= 2
	p[-1] /= 2
	for i in range(1,len(F)-1):
		if np.isnan(F[i-1]):
			p[i] /= 2
		if np.isnan(F[i+1]):
			p[i] /= 2
	Z = np.nansum(p)
	CP = np.nancumsum(p)/Z
	return CP


### calculate median (and optionally quartiles) from cumulative probability (assuming stepwise interpolation)
def calcMedFromECDF(x, CP, getQuartiles=False):
	x = np.asarray(x, dtype=float)
	CP = np.asarray(CP, dtype=float)
	p = np.diff(np.concatenate(([0],CP)))
	has_p = p > 0
	x_knots = []
	CP_knots = []
	for i in np.where(has_p)[0]:
		left_open = i > 0 and has_p[i-1]
		right_open = i < len(x)-1 and has_p[i+1]
		x_knots += [ (x[i-1]+x[i])/2 if left_open else x[i], (x[i]+x[i+1])/2 if right_open else x[i] ]
		CP_knots += [ CP[i]-p[i], CP[i] ]
	x_med = np.interp(0.5, CP_knots, x_knots)
	if not getQuartiles:
		return x_med
	x_q1 = np.interp(0.25, CP_knots, x_knots)
	x_q3 = np.interp(0.75, CP_knots, x_knots)
	return x_med, x_q1, x_q3


### calculate mean (boltzmann-weighted) from free energy (assuming linearly-spaced x)
def calcAvgFromFreeEnergy(x, F, T=300):
	kT = ars.kB_kcal*T
	Z = np.nansum(np.exp(-F/kT))
	return np.nansum(x*np.exp(-F/kT))/Z


### place each point in the same image as its preceeding neighbor
def unwrapChain(r, dbox3):
	npoint = r.shape[0]
	r_unwrapped = np.zeros((npoint,3))
	r_unwrapped[0] = r[0]
	for j in range(1,npoint):
		ref = r_unwrapped[j-1]
		r_unwrapped[j] = ref + ars.applyPBC( r[j]-ref, dbox3 )
	return r_unwrapped


### align the principal components of the given points with coordinate axes
def alignPCs(points, indices='all', axis_ranking=[0,1,2], getPCs=False):

	### notes
	# indices gives the points from which to center, calculate PCs, and rotate.
	# axis_ranking gives the PC that each axis gets (in default, x-axis gets largest PC).
	# as is standard, the positions array contains points in the first dimension and
	  # coordinates in the second; in covariance terminology, this translates to 
	  # observations in rows and variables in columns.

	### add time dimension to single frames
	points, ndim_add = ars.padDims(points,3)

	### interpret input
	if isinstance(indices, str) and indices == 'all':
		indices = np.arange(points.shape[1])
	elif ars.isinteger(indices):
		indices = np.arange(indices)
	elif not ars.isarray(indices) or not ars.isinteger(indices[0]):
		print("Error: indices must be 'auto', integer, or int array.\n")
		sys.exit(1)

	### count
	nstep = points.shape[0]
	npoint = points.shape[1]
	points_aligned = np.zeros((nstep,npoint,3))
	PCs = np.zeros((nstep,3,3))

	### loop over steps
	PCs_curr = None
	for i in range(nstep):
		PCs_prev = PCs_curr

		### center about the given points
		com = np.mean(points[i,indices], axis=0)
		r_centered = points[i] - com

		### get principal components
		cov = np.cov(r_centered[indices], rowvar=False)				
		eigenvalues, eigenvectors = np.linalg.eigh(cov)
		PCs_decreasing = eigenvectors[:,np.argsort(eigenvalues)[::-1]]
		PCs_curr = PCs_decreasing[:,axis_ranking]

		### enforce right-handedness
		if np.linalg.det(PCs_curr) < 0:
			PCs_curr[:,-1] *= -1

		### match directions with previous frame
		if PCs_prev is not None:
			dots = np.sum(PCs_prev * PCs_curr, axis=0)
			PCs_curr[:,dots<0] *= -1

		### rotate positions, add back center
		points_aligned[i] = r_centered @ PCs_curr + com
		PCs[i] = PCs_curr

	### remove time dimension from single frames
	points_aligned = ars.trimDims(points_aligned, ndim_add)
	PCs = ars.trimDims(PCs, ndim_add)

	### results
	output = [ points_aligned ]
	if getPCs: output.append(PCs)
	if len(output) == 1: output = output[0]
	return output


### rigidly superimpose points onto a reference structure (Kabsch algorithm)
def kabschAlgorithm(r_real, r_ideal, indices='all', getR=False, pivot='com', axis=None):

	### notes
	# this version of the Kabsch algorithm matches the wikipedia version, which
	  # retains the row-vector convention throughout the calculations; other version
	  # perform the linera algebra with column-vector notation, and others mix them
	  # and produce incorrect results; but rest assured this one is correct.

	### interpret indices
	if isinstance(indices, str) and indices == 'all':
		indices = np.arange(len(r_real))
	elif ars.isinteger(indices):
		indices = np.arange(indices)
	elif not ars.isarray(indices) or not ars.isinteger(indices[0]):
		print("Error: indices must be 'all', integer, or int array.\n")
		sys.exit(1)

	### interpret pivot
	if isinstance(pivot, str) and pivot == 'com':
		pivot_real = np.mean(r_real[indices], axis=0)
		pivot_ideal = np.mean(r_ideal[indices], axis=0)
	elif ars.isarray(pivot) and ars.isnumber(pivot[0]) and len(pivot) == 3:
		pivot_real = pivot_ideal = np.asarray(pivot, dtype=float)
	else:
		print("Error: pivot must be 'com' or a 3-element array.\n")
		sys.exit(1)

	### interpret axis
	noRotation = False
	if axis is not None:
		if ars.isnumber(axis) and float(axis) == 0:
			noRotation = True
		elif ars.isnumber(axis) and float(axis) in (1,2,3):
			axis = np.eye(3)[int(float(axis))-1]
		elif ars.isarray(axis) and ars.isnumber(axis[0]) and len(axis) == 3:
			axis = ars.unitVector(np.asarray(axis))
		else:
			print("Error: axis must be None, 0, 1, 2, 3, or a 3-element array.\n")
			sys.exit(1)

	### center both sets of points
	r_real_centered = r_real - pivot_real
	r_ideal_centered = r_ideal - pivot_ideal

	### no rotation
	if noRotation:
		R = np.eye(3)

	### free rotation: covariance and SVD
	elif axis is None:
		H = r_real_centered[indices].T @ r_ideal_centered[indices]
		U, S, Vt = np.linalg.svd(H)

		### enforce right-handedness
		if np.linalg.det(U@Vt) < 0:
			U[:,-1] *= -1

		### rotation matrix
		R = U @ Vt

	### rotation about axis: Rodrigues' formula
	else:

		### variables
		x = r_real_centered[indices]
		y = r_ideal_centered[indices]

		### rotation angle
		a = np.sum(x*y) - np.sum((x@axis)*(y@axis))
		b = axis @ np.sum(np.cross(x,y), axis=0)
		theta = np.arctan2(b, a)

		### axis cross-product matrix
		K = np.array([[0,-axis[2],axis[1]], [axis[2],0,-axis[0]], [-axis[1],axis[0],0]])

		### rotation matrix
		R = (np.eye(3) + np.sin(theta)*K + (1-np.cos(theta))*(K@K)).T

	### rotate positions, add ideal pivot
	r_real_rot = r_real_centered @ R
	r_real_aligned = r_real_rot + pivot_ideal

	### results
	output = [ r_real_aligned ]
	if getR: output.append(R)
	if len(output) == 1: output = output[0]
	return output


### calculate mean structure of trajectory
def calcMeanStructure(points, indices='all', max_iter=100, tol=1e-6, pivot='com', axis=None):

	### interpret input
	if isinstance(indices, str) and indices == 'all':
		indices = np.arange(len(points[0]))
	elif ars.isinteger(indices):
		indices = np.arange(indices)
	elif not ars.isarray(indices) or not ars.isinteger(indices[0]):
		print("Error: indices must be 'all', integer, or int array.\n")
		sys.exit(1)

	### initialize reference positions
	r_ref = points[0].copy()

	### iteratively find
	for _ in range(max_iter):
		points_aligned = np.zeros_like(points)

		### loop over frames
		for i, r_frame in enumerate(points):
			points_aligned[i] = ars.kabschAlgorithm(r_frame, r_ref, indices=indices, pivot=pivot, axis=axis)

		### check for convergence
		r_mean = np.mean(points_aligned, axis=0)
		rmsd = np.sqrt(np.mean(np.sum((r_mean[indices] - r_ref[indices]) ** 2, axis=1)))
		if rmsd < tol:
			break
		r_ref = r_mean

	### result
	return r_mean


### convert oxDNA quaternion to coordinate axes
def quatToAxes(q):
	a = np.zeros((3,3))

	a[0,0] = q[0]*q[0] + q[1]*q[1] - q[2]*q[2] - q[3]*q[3]
	a[0,1] = 2*(q[1]*q[2] + q[0]*q[3])
	a[0,2] = 2*(q[1]*q[3] - q[0]*q[2])

	a[1,0] = 2*(q[1]*q[2] - q[0]*q[3])
	a[1,1] = q[0]*q[0] - q[1]*q[1] + q[2]*q[2] - q[3]*q[3]
	a[1,2] = 2*(q[2]*q[3] + q[0]*q[1])

	a[2,0] = 2*(q[1]*q[3] + q[0]*q[2])
	a[2,1] = 2*(q[2]*q[3] - q[0]*q[1])
	a[2,2] = q[0]*q[0] - q[1]*q[1] - q[2]*q[2] + q[3]*q[3]

	### result
	return a


### convert oxDNA quaternions to coordinate axes, for every particle in a single frame or a trajectory
def quatsToAxes(quats):

	### add time dimension to single frames
	quats, ndim_add = ars.padDims(quats,3)

	### initialize
	nstep = quats.shape[0]
	npoint = quats.shape[1]
	axes = np.zeros((nstep,npoint,3,3))

	### calculations
	ars.initStatusBar("Computing axes")
	for i in range(nstep):
		for j in range(npoint):
			axes[i,j] = ars.quatToAxes(quats[i,j])
		ars.updateStatusBar(i,nstep)

	### remove time dimension from single frames
	axes = ars.trimDims(axes, ndim_add)

	### result
	return axes


### convert coordinate axes to oxDNA quaternion
def axesToQuat(a):
	q = np.zeros(4)

	trace = a[0,0] + a[1,1] + a[2,2]
	if trace > 0.0:
		s = 0.5 / np.sqrt(trace + 1.0)
		q[0] = 0.25 / s
		q[1] = (a[1,2] - a[2,1]) * s
		q[2] = (a[2,0] - a[0,2]) * s
		q[3] = (a[0,1] - a[1,0]) * s

	elif a[0,0] > a[1,1] and a[0,0] > a[2,2]:
		s = 2.0 * np.sqrt(1.0 + a[0,0] - a[1,1] - a[2,2])
		q[0] = (a[1,2] - a[2,1]) / s
		q[1] = 0.25 * s
		q[2] = (a[1,0] + a[0,1]) / s
		q[3] = (a[2,0] + a[0,2]) / s

	elif a[1,1] > a[2,2]:
		s = 2.0 * np.sqrt(1.0 + a[1,1] - a[0,0] - a[2,2])
		q[0] = (a[2,0] - a[0,2]) / s
		q[1] = (a[1,0] + a[0,1]) / s
		q[2] = 0.25 * s
		q[3] = (a[2,1] + a[1,2]) / s

	else:
		s = 2.0 * np.sqrt(1.0 + a[2,2] - a[0,0] - a[1,1])
		q[0] = (a[0,1] - a[1,0]) / s
		q[1] = (a[2,0] + a[0,2]) / s
		q[2] = (a[2,1] + a[1,2]) / s
		q[3] = 0.25 * s

	### result
	return q


### split particles into backbone and base sites, adding appropriate bonds
def splitNucleotides(points, axes, bonds, props=None, types=None, radii_other=None):

	### notes
	# works with single frames (npoint x 3) or trajectories (nstep x npoint x 3).
	# each particle keeps its original index (nucleotides become backbone sites),
	  # and base sites are appended afterwards, in the same order as the nucleotides.
	# if types is given, only particles of types 1-4 are treated as nucleotides;
	  # all other particles are left in place with their original orientation and
	  # radii_other (npoint x 3, nm) as their size.
	# props is a list of npoint-element per-particle arrays (molecules, colors,
	  # etc.), each of which is extended so that it matches the split particles.

	### add time dimension to single frames
	points, ndim_add = ars.padDims(points,3)
	axes = ars.padDims(axes,4)[0]

	### counts
	nstep = points.shape[0]
	npoint = points.shape[1]

	### identify nucleotides
	if types is None:
		isNt = np.ones(npoint, dtype=bool)
	else:
		isNt = (np.asarray(types) >= 1) & (np.asarray(types) <= 4)
	nts = np.where(isNt)[0]
	others = np.where(~isNt)[0]
	nnt = len(nts)
	if len(others) and radii_other is None:
		print("Error: Radii required for non-nucleotide particles.\n")
		sys.exit(1)

	### initialize
	points_split = np.zeros((nstep,npoint+nnt,3))
	quats = np.zeros((nstep,npoint+nnt,4))
	quats[:,:,0] = 1

	### split position data
	points_split[:,others] = points[:,others]
	points_split[:,nts] = points[:,nts] + ars.ox2nm*(-0.34*axes[:,nts,0] + 0.3408*axes[:,nts,1])
	points_split[:,npoint:] = points[:,nts] + ars.ox2nm*(0.4*axes[:,nts,0])

	### calculate orientation data
	ars.initStatusBar("Computing quaternions")
	for i in range(nstep):
		for k,j in enumerate(nts):
			quats[i,npoint+k] = ars.axesToQuat(axes[i,j])
		for j in others:
			quats[i,j] = ars.axesToQuat(axes[i,j])
		ars.updateStatusBar(i,nstep)

	### add base to backbone bonds
	bondType = int(max(bonds[:,0]))+1 if len(bonds) else 2
	for k,j in enumerate(nts):
		bonds = np.append(bonds,[[bondType,j+1,npoint+k+1]], axis=0)

	### per-particle properties
	if props is not None:
		props = [ np.concatenate((prop,np.asarray(prop)[nts])) for prop in props ]

	### bead sizes
	radii = np.full((npoint+nnt,3), 0.34/2)
	radii[npoint:,2] = 0.17/2
	if len(others): radii[others] = np.asarray(radii_other)[others]

	### add time dimension to single frames
	points_split = ars.trimDims(points_split, ndim_add)
	quats = ars.trimDims(quats, ndim_add)

	### results
	output = [ points_split, quats, radii, bonds ]
	if props is not None: output.append(props)
	return output


### calculate hydrogen bond energy between two nucleotides
def calcHbondEnergy(r1, axes1, r2, axes2, dbox):

	### notes
	# assumes positions are in oxDNA units

	### f1 parameters
	HYDR_EPS = 1.077
	HYDR_A = 8.0
	HYDR_R0 = 0.4
	HYDR_RC = 0.75
	HYDR_BLOW = -126.243
	HYDR_RLOW = 0.34
	HYDR_RCLOW = 0.276908
	HYDR_BHIGH = -7.87708
	HYDR_RHIGH = 0.7
	HYDR_RCHIGH = 0.783775

	### f4 parameters
	HYDR_F4_PARAMS = {
		"theta1": dict(a=1.5, b=4.16038, t0=0.0, ts=0.7, tc=0.952381),
		"theta2": dict(a=1.5, b=4.16038, t0=0.0, ts=0.7, tc=0.952381),
		"theta3": dict(a=1.5, b=4.16038, t0=0.0, ts=0.7, tc=0.952381),
		"theta4": dict(a=0.46, b=0.133855, t0=np.pi, ts=0.7, tc=3.10559),
		"theta7": dict(a=4.0, b=17.0526, t0=np.pi/2, ts=0.45, tc=0.555556),
		"theta8": dict(a=4.0, b=17.0526, t0=np.pi/2, ts=0.45, tc=0.555556),
	}

	### radial part of the potential
	def f1(r, eps=HYDR_EPS, a=HYDR_A, r0=HYDR_R0,
			  blow=HYDR_BLOW, rlow=HYDR_RLOW, rclow=HYDR_RCLOW,
			  bhigh=HYDR_BHIGH, rhigh=HYDR_RHIGH, rchigh=HYDR_RCHIGH):

		if r <= rclow or r > rchigh:
			return 0.0

		def tmp(rr):
			return 1.0 - np.exp(-(rr - r0) * a)

		shift = eps * tmp(rhigh) ** 2 - eps * bhigh * (rhigh - rchigh) ** 2

		if rhigh < r <= rchigh:
			return eps * bhigh * (r - rchigh) ** 2
		elif rlow < r <= rhigh:
			return eps * tmp(r) ** 2 - shift
		else:
			return eps * blow * (r - rclow) ** 2

	### angular part of the potential
	def f4(cos_theta, theta_key):
		p = HYDR_F4_PARAMS[theta_key]
		a, b, t0, ts, tc = p["a"], p["b"], p["t0"], p["ts"], p["tc"]

		cos_theta = np.clip(cos_theta, -1.0, 1.0)
		theta = np.arccos(cos_theta)
		dtheta = theta - t0

		if abs(dtheta) > tc:
			return 0.0
		elif abs(dtheta) <= ts:
			return 1.0 - a * dtheta ** 2
		else:
			return b * (tc - abs(dtheta)) ** 2
		return f4_sub(cos_theta, p["a"], p["b"], p["t0"], p["ts"], p["tc"])

	### hydrogen bonding site
	base1 = r1 + 0.4*axes1[0]
	base2 = r2 + 0.4*axes2[0]

	### base pairing vector
	r12 = ars.applyPBC(base2 - base1, dbox)
	r12_mag = np.linalg.norm(r12)
	r12_unit = r12 / r12_mag

	### check limits
	if not (HYDR_RCLOW < r12_mag < HYDR_RCHIGH):
		return 0.0

	### trig calculations
	cost1 = -np.dot(axes1[0], axes2[0])
	cost2 = -np.dot(axes2[0], r12_unit)
	cost3 = np.dot(axes1[0], r12_unit)
	cost4 = np.dot(axes1[2], axes2[2])
	cost7 = -np.dot(axes2[2], r12_unit)
	cost8 = np.dot(axes1[2], r12_unit)

	### functions
	f1 = f1(r12_mag)
	f4t1 = f4(cost1, "theta1")
	f4t2 = f4(cost2, "theta2")
	f4t3 = f4(cost3, "theta3")
	f4t4 = f4(cost4, "theta4")
	f4t7 = f4(cost7, "theta7")
	f4t8 = f4(cost8, "theta8")

	### result
	return f1 * f4t1 * f4t2 * f4t3 * f4t4 * f4t7 * f4t8


### histogram that supports partial splitting data points between bins when near the border
def fractionalHist(data, bin_edges, alpha=1, limit_left='taper', limit_right='taper'):

	### notes
	# this script assumes constant bin width.
	# this method gives the same results as a normal histogram as alpha approaches infinity.
	# taper - treat like the other fractional bins, tapering bin_width/2 outside the limit.
	# cut - treat outside half like a canonical bin, with full attribution up to limit.
	# extend - full attribution from bin center past limit to infinity.

	### check input
	if alpha < 1:
		print("Error: alpha must be >= 1 for fractional histogram.\n")
		sys.exit(1)

	### metadata
	centers = (bin_edges[:-1] + bin_edges[1:]) / 2
	counts = np.zeros_like(centers)
	bin_width = bin_edges[1] - bin_edges[0]
	scale = 0.5**(alpha-1)

	### loop over data
	for x in data:

		# left limit
		if x <= centers[0]:
			if limit_left == 'taper':
				frac = (centers[0]-x) / bin_width
				if frac <= 0.5:
					counts[0] += 1 - (frac**alpha)/scale
				elif frac < 1:
					counts[0] += ((1-frac)**alpha)/scale
			elif limit_left == 'cut':
				if x > centers[0] - bin_width/2:
					counts[0] += 1.0
			elif limit_left == 'extend':
				counts[0] += 1.0
			else:
				print("Error: Unknown left end type, must be taper, cut, or extend.\n")
				sys.exit(1)
			continue

		# right limit
		if x >= centers[-1]:
			if limit_right == 'taper':
				frac = (x-centers[-1]) / bin_width
				if frac <= 0.5:
					counts[-1] += 1 - (frac**alpha)/scale
				elif frac < 1:
					counts[-1] += ((1-frac)**alpha)/scale
			elif limit_right == 'cut':
				if x < centers[-1] + bin_width/2:
					counts[-1] += 1.0
			elif limit_right == 'extend':
				counts[-1] += 1.0
			else:
				print("Error: Unknown right end type, must be taper, cut, or extend.\n")
				sys.exit(1)
			continue

		### regular bins
		for i in range(len(centers)-1):
			c_left = centers[i]
			c_right = centers[i+1]
			if c_left <= x <= c_right:
				frac_left = (x - c_left) / bin_width
				if frac_left <= 0.5:
					counts[i] += 1 - (frac_left**alpha)/scale
					counts[i+1] += (frac_left**alpha)/scale
				else:
					counts[i] += ((1-frac_left)**alpha)/scale
					counts[i+1] += 1 - ((1-frac_left)**alpha)/scale
				break

	### result
	return counts


### calculate optimum number of histogram bins
def optbins(A, maxM):
	N = len(A)
	logp = np.zeros(maxM)
	for M in range(1, maxM+1):
		n = np.histogram(A,bins=M)[0]
		part1 = N*np.log(M) + gammaln(M/2) - gammaln(N+M/2)
		part2 = -M*gammaln(1/2) + np.sum(gammaln(n+1/2))
		logp[M-1] = part1 + part2
	optM = np.argmax(logp) + 1
	return optM


### calculate sem using autocorrelation method
def calcSEMautocorr(A, hush=False):
	if np.isscalar(A):
		return 0
	tau = ars.calcCorrTime(A, hush)
	tau_int = 1 + 2*tau
	Neff = len(A)/tau_int
	return np.nanstd(A) / np.sqrt(Neff)


### calculate correlation time
def calcCorrTime(A, hush=False):
	A = np.asarray(A, dtype=float)
	if any(np.isnan(A)) or min(A) == max(A):
		acf = ars.calcAutocorrSafe(A)
	else:
		acf = ars.calcAutocorr(A)

	### Sokal window method
	M = 5
	tau = None
	tau_cumsum = np.cumsum(acf[1:])
	for i, tau_est in enumerate(tau_cumsum):
		if i + 1 >= M * tau_est:
			tau = tau_est
			break

	### check for unconverged correlation
	if tau == None:
		print("Error: Correlation time estimate did not converge.\n")
		sys.exit(1)

	### check for uncorrelated data
	if tau < 1:
		tau = 0

	### check for poor estimate
	tau_int = 1+2*tau
	if not hush and len(A) < 50*tau_int:
		print("Warning: Correlation time estimate could be inaccurate.\n")
	
	### result
	return tau


### calculate autocorrelation function (slow but intuitive)
def calcAutocorrSlow(A):
	N = len(A)
	Ac = A - np.mean(A)
	acv = np.zeros(N)
	for l in range(N):
		acv[l] = np.dot(Ac[:N-l], Ac[l:N]) / (N-l)
	acf = acv / acv[0]
	return acf


### calculate autocorrelation function (fast but unintuitive)
def calcAutocorr(A):
	N = len(A)
	Ac = A - np.mean(A)
	fft_size = 2 ** int(np.ceil(np.log2(2 * N)))
	fft_data = np.fft.fft(Ac, n=fft_size)
	psd = fft_data * np.conj(fft_data)
	acv = np.fft.ifft(psd).real[:N]
	acv /= np.arange(N, 0, -1)
	acf = acv / acv[0]
	return acf


### calculate autocorrelation function (with safe handling of missing values)
def calcAutocorrSafe(A):
	A = np.asarray(A, dtype=float)
	valid = ~np.isnan(A)
	Ac = A - np.nanmean(A)
	acf = np.zeros(len(A))
	acf[0] = 1.0
	var = np.nansum(Ac[valid]**2)
	if var == 0:
		return acf
	for k in range(1, len(A)):
		v = valid[:-k] & valid[k:]
		npair = np.sum(v)
		if npair < 1:
			acf[k] = 0.0
			continue
		num = np.sum(Ac[:-k][v] * Ac[k:][v])
		acf[k] = num / var
	return acf


### calculate sem assuming independent measurements
def calcSEM(A):
	return np.std(A) / np.sqrt(len(A))


### check for overlap between a bead and a list of beads
def checkOverlap(r0, r_other, sigma, dbox3):
	return np.any(np.linalg.norm(ars.applyPBC(r_other-r0, dbox3),axis=1) < sigma)


### smooth evenly-spaced time series with moving average
def movAvgFilter(A, stride=1):
	if stride < 1:
		print("Flag: Skipping moving average, stride must be positive integer.")
		return A
	kernel = np.ones(stride)
	full = np.convolve(A, kernel, mode='full')
	counts = np.convolve(np.ones(len(A)), kernel, mode='full')
	center = (stride - 1) // 2
	full = full[center : center + len(A)]
	counts = counts[center : center + len(A)]
	return full / counts


### smooth evenly-spaced time series with Gaussian kernel
def gaussFilter(A, sigma):
	if sigma < 1:
		print("Flag: Skipping Gaussian filter, sigma must be positive integer.")
		return A
	return gaussian_filter1d(A, sigma)


### adjust number of points in evenly-spaced time series
def resample(A, npoint):
	t_in = np.arange(len(A))
	t_out = np.linspace(t_in[0], t_in[-1], npoint)
	A_out = np.interp(t_out, t_in, A)
	coarse_time = (len(A)-1)/(npoint-1)
	return A_out, coarse_time


################################################################################
### Expressions

### divide vector by magnitude
def unitVector(vector):
	return vector / np.linalg.norm(vector)


### correlation between two vectors
def calcUnitDot(v0, v1):
	v0_u = ars.unitVector(v0)
	v1_u = ars.unitVector(v1)
	dot = np.clip(np.dot(v0_u, v1_u), -1, 1)
	return dot


### angle between two vectors
def calcAngle(v0, v1):
	return np.degrees(np.arccos(ars.calcUnitDot(v0, v1)))


### apply periodic boundary condition
def applyPBC(r, dbox):

	### notes
	# handles single values, single points, or arrays of points
	# dbox can be single value or ndim-element array
	# arrays must be numpy arrays

	return r - dbox*np.round(r/dbox)


### unit vector with random orientaiton and given number of dimensions
def randUnitVec(rng=np.random, ndim=3):
	return ars.unitVector(rng.normal(size=ndim))


### vector randomly placed within box
def randPos(dbox3, rng=np.random):
	if ars.isnumber(dbox3):
		dbox3 = np.ones(3)*dbox3
	x = np.zeros(3)
	for i in range(3):
		x[i] = rng.uniform(-dbox3[i]/2, dbox3[i]/2)
	return x


### calculate weighted mean
def calcMean(A, weights=None):
	if weights is None:
		return np.mean(A)
	else:
		return np.sum(weights*A)/np.sum(weights)


### calculate weighted standard deviation
def calcNormStats(A, weights=None):
	if weights is None:
		return np.mean(A), np.std(A)
	else:
		sumw = np.sum(weights)
		mu = np.sum(weights*A)/sumw
		sigma = np.sqrt(np.sum(weights*(A-mu)**2)/sumw)
		return mu, sigma


### calculate factorial
def factorial(n):
	if not ars.isinteger(n):
		print("Error: Cannot calculate factorial of float.\n")
		sys.exit(1)
	return np.prod(np.arange(1,n+1))


################################################################################
### Random

### get common nice colors
def getColor(color,scaled=False):

	### colors
	if color == 'sky':
		rgb = np.array([118,214,255])
	elif color == 'orchid':
		rgb = np.array([122,129,255])
	elif color == 'teal':
		rgb = np.array([0,145,147])
	elif color == 'purple':
		rgb = np.array([68,1,84])

	### greys
	elif color == 'mercury':
		rgb = np.array([235,235,235])
	elif color == 'silver':
		rgb = np.array([214,241,241])
	elif color == 'grey':
		rgb = np.array([153,153,153])
	elif color == 'steel':
		rgb = np.array([122,122,122])

	### unrecognized
	else:
		print("Error: Unknown color.\n")
		sys.exit(1)

	### fractional
	if scaled:
		rgb = rgb/255

	### result
	return rgb


### get colormap that matches name
def getCmap(name):

	### try to find colormap
	try:
		return plt.get_cmap(name)
	except ValueError:
		pass

	### try to find color
	if mcolors.is_color_like(name):
		color = mcolors.to_rgb(name)
		return mcolors.LinearSegmentedColormap.from_list(name, [color, color])

	### error
	print("Error: Cound not find colormap or color.\n")
	sys.exit(1)


### get softened version of color
def soften(color, alpha):
	rgb = np.array(mcolors.to_rgb(color))
	rgb_soft = alpha * rgb + (1 - alpha)
	return tuple(rgb_soft)


### determine test color (black or white) from background luminescence
def getTextColor(color, threshold=0.5):
	lum =  0.299*color[0] + 0.587*color[1] + 0.114*color[2]
	if lum > threshold:
		return 'black'
	else:
		return 'white'


### print status bar header
def initStatusBar(description, length=30):

	### dynamic output
	if sys.stdout.isatty():
		print(f"{description}:")

	### static output
	else:
		if len(description) > length-8:
			print("Flag: Status bar description too long.")
			description = description[:length-6]
		pad = length - len(description) - 4
		print(f"{'='*(length)}")
		print(f"-- {description} {'-'*pad}")


### print status bar during loop iterations
def updateStatusBar(i, n, length=30, units='steps'):

	### dynamic output
	if sys.stdout.isatty():
		if i < n-1:
			print(f"\r-- {i+1}/{n} {units}", end='', flush=True)
		else:
			print(f"\r-- {n}/{n} {units}")

	### static output
	else:
		nchar_before = length*i // n
		nchar_after = length*(i+1) // n
		nchar_add = nchar_after - nchar_before
		print("=" * nchar_add, end='', flush=True)
		if i == n-1:
			print(flush=True)


### print status bar during loop iterations
def updateStatusBarContinuous(t, dt, t_max, length=30):

	### dynamic output
	if sys.stdout.isatty():
		if t < t_max:
			print(f"\r-- {int(t/t_max*100)}% complete", end='', flush=True)
		else:
			print(f"\r-- 100% complete")

	### static output
	else:
		nchar_before = int(length*(t-dt) // t_max)
		nchar_after = int(length*t // t_max)
		nchar_add = nchar_after - nchar_before
		print("=" * nchar_add, end='', flush=True)
		if t == t_max:
			print(flush=True)


### sort points into molecules
def sortPointsByMolecule(points, molecules):
	nstep = points.shape[0]
	npoint = points.shape[1]
	nmolecule = int(max(molecules))
	points_moleculed = [None]*nmolecule
	for m in range(nmolecule):
		points_moleculed[m] = np.zeros((nstep,sum(molecules==m+1),3))
	for i in range(nstep):
		nmolecule_count = np.zeros(nmolecule, dtype=int)
		for j in range(npoint):
			points_moleculed[molecules[j]-1][i,nmolecule_count[molecules[j]-1]] = points[i,j]
			nmolecule_count[molecules[j]-1] += 1
	return points_moleculed


### determine if position array contains any dummy beads
def checkAnyDummy(r):
	return np.any(np.all(r==0, axis=1))


### determine if position array contains any dummy beads
def checkAllDummy(r):
	return np.all(r==0)


### trim op and PMF array to match finite values of PMF array
def trimUS(op, PMF, PMF_err):
	finite_idxs = np.isfinite(PMF)
	start_idx = np.argmax(finite_idxs)
	end_idx = len(PMF) - np.argmax(finite_idxs[::-1])
	op_trimmed = op[start_idx:end_idx]
	PMF_trimmed = PMF[start_idx:end_idx]
	PMF_err_trimmed = PMF_err[start_idx:end_idx]
	return op_trimmed, PMF_trimmed, PMF_err_trimmed


### add empty dimensions to array until target number of dimensions reached
def padDims(A, ndim):
	ndim_add = max([0,ndim-len(A.shape)])
	for i in range(ndim_add):
		A = A[np.newaxis]
	return A, ndim_add


### remove specified dimensions from start of array
def trimDims(A, ndim_trim=0):
	for i in range(ndim_trim):
		A = A[0]
	return A


### determine if file exists
def checkFileExist(file, name="the", required=True, requireData=False, hush=False):
	if os.path.isfile(file):
		if not requireData or os.path.getsize(file):
			return True
		else:
			print(f"Error: {name} file has no content:")
			print(file + "\n")
			sys.exit(1)
	else:
		if required:
			print(f"Error: Could not find {name} file:")
			print(file + "\n")
			sys.exit(1)
		else:
			if not hush:
				print(f"Flag: Could not find {name} file.")
			return False


### insert suffix before extension (last dot)
def addSuffix(file, suffix):
	base, ext = os.path.splitext(file)
	return base + suffix + ext


### change extension
def changeExtension(file, ext):
	base = os.path.splitext(file)[0]
	return base + '.' + ext


### creates new folder, only if it doesn't already exist
def createSafeFold(newFold):
	os.makedirs(newFold, exist_ok=True)


### creates new empty folder
def createEmptyFold(newFold):
	if os.path.exists(newFold):
		shutil.rmtree(newFold)
	os.makedirs(newFold)


### render array compactly
def compressArr(A):
	if not ars.isarray(A):
		return str(A)
	elif len(A) == 1:
		return str(A[0])
	elif len(A) == 2:
		return f"[{A[0]} {A[1]}]"
	elif min(A) == max(A):
		return f"[{A[0]} ... {A[0]}]"
	elif all(A[i]+1 == A[i+1] for i in range(len(A)-1)):
		return f"[{A[0]} ... {A[-1]}]"
	else:
		return str(np.asarray(A))


### clip and normalize between two values
def clipNorm(x, a, b):
	if b <= a:
		print("Error: Upper clip limit must be greater than lower clip limit.\n")
		sys.exit(1)
	return np.clip((x - a) / (b - a), 0, 1)


### test if variable is numeric (both float and integer count)
def isnumber(x):
	try:
		float(x)
		return True
	except:
		return False


### test if variable is an integer (both python int and numpy int count)
def isinteger(x):
	if isinstance(x, int) or isinstance(x, np.int64):
		return True
	return False


### check if variable is an array (both list and numpy array count)
def isarray(x, includeTuple=True):
	if isinstance(x, list) or isinstance(x, np.ndarray):
		return True
	elif includeTuple and isinstance(x, tuple):
		return True
	return False


################################################################################
### Command Line

### argparse help formatter with color (python 3.14+ already has color built in)
class ColorHelpFormatter(argparse.HelpFormatter):

	### color codes
	c_heading = "\033[1;34m"
	c_prog = "\033[1;35m"
	c_flag = "\033[36m"
	c_meta = "\033[33m"
	c_end = "\033[0m"

	### color the finished help text, so the column alignment is not affected
	def format_help(self):
		text = super().format_help()

		### skip if python colors natively or if color is not appropriate
		if sys.version_info >= (3,14): return text
		if not sys.stdout.isatty() or 'NO_COLOR' in os.environ or os.environ.get('TERM') == 'dumb': return text

		### section headings and usage
		text = re.sub(r'^(usage:)', self.c_heading + r'\1' + self.c_end, text, flags=re.M)
		text = re.sub(r'^([A-Za-z][A-Za-z ]*:)$', self.c_heading + r'\1' + self.c_end, text, flags=re.M)

		### program name (in usage only)
		text = re.sub(r'(?<=usage:\x1b\[0m )' + re.escape(self._prog), self.c_prog + self._prog + self.c_end, text, count=1)

		### flags, followed by their metavars if present
		flag = r'(?<![\w-])(-{1,2}[A-Za-z][\w-]*)'
		meta = r'(?: (\{[^}\s]*\}|[A-Z][A-Z0-9_]*)(?![\w]))?'
		def colorFlag(m):
			out = self.c_flag + m.group(1) + self.c_end
			if m.group(2): out += ' ' + self.c_meta + m.group(2) + self.c_end
			return out
		text = re.sub(flag + meta, colorFlag, text)

		### result
		return text
