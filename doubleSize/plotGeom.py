import numpy as np
import math
import os
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# --- Parameters ---
filename = 'nodes.out'

TX = 471; TY = 81; TZ = 190

# --- Load data ---
v = np.fromfile(filename, dtype=np.float32, sep=' ')

assert v.size == TX * TY * TZ, f'数据量不匹配：期望 {TX*TY*TZ}，实际 {v.size}'

# Reshape: MATLAB reshapes column-major (Fortran order)
tmp = v.reshape((TZ, TY, TX), order='F')   # tmp[k, j, i]

A = tmp.copy()  # A[k, j, i], shape: (TZ, TY, TX)


print(A.shape)
print(f'{A.min():.6f}  {A.max():.6f}')

# --- Build G: reverse X axis, swap k and i ---
# MATLAB: G(TX-i+1, j, k) = A(k, j, i)  for i=1..TX, j=1..TY, k=1..TZ
# In 0-based: G[TX-1-i, j, k] = A[k, j, i]
# This is equivalent to: take A[0:TZ, :, :] and transpose/flip axes

#TX = 110
G = np.zeros((TX, TY, TZ), dtype=np.float32)
for i in range(TX):
    for j in range(TY):
        for k in range(TZ):
            G[i, j, k] = A[k, j, i]

# --- Remap solid values ---
# Replace 1 -> 0 (gas)
wettingSolidIdx = 3
nonWettingSolidIdx = 2
liquidIdx = 1
gasIdx = 0
G[G == 1] = gasIdx

# --- Solid initialization ---
# Replace -1 -> solidIdx
G[G == -1] = wettingSolidIdx



# --- Extend domain in Y by Ny_extra --- 
Ny_extra = 0 
G_Y_ext = gasIdx * np.ones((TX, TY + Ny_extra, TZ), dtype=np.float32)

G_Y_ext[:, Ny_extra : Ny_extra + TY, :] = G
G = G_Y_ext
TY_old = TY
TY = TY + Ny_extra


# --- Extract the single small leaf ---
singleSmallLeafStart = 20
TX_singleSmallLeaf = 100 

# Extract the small leaf
G_singleSmallLeaf_original = np.zeros([TX_singleSmallLeaf,
    TY, 100 - 14])

floor = 12

secondRegion = 20
for i in range(TX):
    if i >= singleSmallLeafStart and i < singleSmallLeafStart + TX_singleSmallLeaf:
        for j in range(TY):
            for k in range(14, 100):
                G_singleSmallLeaf_original[i - singleSmallLeafStart, j, k - 14] = G[i, j, k]

for i in range(TX):
    if i > singleSmallLeafStart + TX_singleSmallLeaf - secondRegion and i < singleSmallLeafStart + TX_singleSmallLeaf:
        #print("condition met")
        for j in range(TY):
            if j >= floor and j < 32:
                for k in range(70, 100):
                    #print("condition met")
                    G_singleSmallLeaf_original[i - singleSmallLeafStart, j, k - 14] = gasIdx

# G_singleSmallLeaf_original = G[
#     singleSmallLeafStart:singleSmallLeafStart + TX_singleSmallLeaf,
#     :, 14:100
# ].copy()

# Create a gas-filled array with the full Z dimension
G_singleSmallLeaf = gasIdx * np.ones(
    (TX_singleSmallLeaf, TY, TZ),
    dtype=G.dtype
)

# Centre the small leaf in the Z direction
Z_leaf = G_singleSmallLeaf_original.shape[2]  # 33
Z_start = (TZ - Z_leaf) // 2
Z_end = Z_start + Z_leaf

G_singleSmallLeaf[:TX_singleSmallLeaf, :, Z_start:Z_end] = G_singleSmallLeaf_original

print("Small leaf shape:", G_singleSmallLeaf.shape)
print("Small leaf Z range:", Z_start, "to", Z_end - 1)

# --- Merge: single small leaf and original geometry ---
# --- Merge: single small leaf and original geometry ---

TX_original = G.shape[0]

X_overlap = 45 # Increase this to bring the leaves closer together

# New X dimension
TX_merge = TX_singleSmallLeaf + TX_original - X_overlap

G_merge = gasIdx * np.ones(
    (TX_merge, TY, TZ),
    dtype=G.dtype
)

# Place the small leaf first
G_merge[:TX_singleSmallLeaf, :, :] = G_singleSmallLeaf

# Place original geometry shifted towards the small leaf
original_start = TX_singleSmallLeaf - X_overlap

# Preserve the original solid voxels where geometries overlap
# original_region = G_merge[
#     original_start:original_start + TX_original, :, :
# ]

#original_region[G != gasIdx] = G[G != gasIdx]

G = G_merge
TX = G.shape[0]


# --- Extend domain in X by Nx_extra ---
Nx_extra = 200
G_X_ext = gasIdx*np.ones((TX + Nx_extra, TY, TZ), dtype=np.float32)

# MATLAB: G_ext(Nx_extra : Nx_extra-1+TX, :, :) = G
# MATLAB 1-based inclusive [Nx_extra, Nx_extra-1+TX] -> 0-based [Nx_extra-1, Nx_extra-1+TX)
G_X_ext[Nx_extra - 1 : Nx_extra - 1 + TX, :, :] = G

TX_old = TX
TX = TX + Nx_extra

G = G_X_ext

# --- Set a block of cells to solid (3) ---
# MATLAB: i=1:100, j=1:10  -> 0-based: i=0:100, j=0:10
# This creates space for a reservoir before the leaves start

floor = 12
G[:, 0:floor, 0:TZ] = wettingSolidIdx

reservoirFrontWall_x = Nx_extra - 14
reservoirBackWall_x = 14
reservoirHeight = int(0.9*TY)
reservoirLiquidHeight = int(0.9*reservoirHeight)
reservoirOutletHeight = int(0.33*reservoirHeight)
dx = 10
for i in range(0, TX):
    for j in range(0, TY):
        for k in range(0, TZ):
            
            reservoirBackWallCond = (i >=reservoirBackWall_x) and (i <= reservoirBackWall_x + dx) and (j <= reservoirHeight)
            reservoirFrontWallCond = (i >= reservoirFrontWall_x - dx ) and (i<= reservoirFrontWall_x) and (j > reservoirOutletHeight) and (j <= reservoirHeight)
            
            if G[i,j,k] == gasIdx:
                if reservoirBackWallCond or reservoirFrontWallCond: 
                    #print("condition met")
                    G[i,j,k] = wettingSolidIdx - 1
                    #print("New value is", G[i,j,k])
            
            if G[i,j,k] == gasIdx:
                if (i >= reservoirBackWall_x + dx) and (i <= reservoirFrontWall_x ) and (j < reservoirLiquidHeight):
                    G[i,j,k] = liquidIdx

            # if G[i,j,k] == wettingSolidIdx:
            #     if (i >= reservoirFrontWall_x + dx + X_overlap + TX_singleSmallLeaf):
            #         if (j > floor):
            #             G[i,j,k] = gasIdx
                    
            # if (i > 95) and ( ( k < 5) or ( k> 89) ) and (j < 23):
            #     if G[i,j,k] == gasIdx:
            #         G[i,j,k] = wettingSolidIdx
                    
            # if (i > 205) and (k > 5) and (k < (TZ - 5)) and (j > 6):
            #     if G[i,j,k] == wettingSolidIdx:
            #         G[i,j,k] = gasIdx
                    
            # if (i > 186) and (k > 5) and (k < (TZ - 5)) and (j > 6) and (j < 11):
            #     if G[i,j,k] == wettingSolidIdx:
            #         G[i,j,k] = gasIdx
                    
            # if (i > 197) and (i < 215) and (k > 9) and (k < 34) and (j > 6) and (j < 20):
            #     if G[i,j,k] == wettingSolidIdx:
            #         G[i,j,k] = gasIdx
                    
            # if (i > 197) and (i < 215) and (k > 61) and (k < 85) and (j > 6) and (j < 20):
            #     if G[i,j,k] == wettingSolidIdx:
            #         G[i,j,k] = gasIdx
                    
            # if (i > 92) and (i < 191) and (k > 5) and (k < (TZ - 5)) and (j < 20):
            #     if G[i,j,k] == gasIdx:
            #         G[i,j,k] = 1
        


# Physical Parameters
theta = 30
dens1 = 0.1
dens2 = 0.1
interfaceWidth = 5
surfaceTension=0.00184
tau1=0.64 #relaxation time of droplet
tau2=0.503
clMobility = 0.375
saveInterval = 100
numSteps = int(1e5)

PX = 5
PY = 1
PZ = 1

paramFile = open("params.txt", mode="wt")
paramFile.write(f"{TX}\n")
paramFile.write(f"{TY}\n")
paramFile.write(f"{TZ}\n")
paramFile.write(f"{PX}\n")
paramFile.write(f"{PY}\n")
paramFile.write(f"{PZ}\n")

paramFile.write(f"{theta*np.pi/180}\n")
paramFile.write(f"{dens1}\n")
paramFile.write(f"{dens2}\n")
paramFile.write(f"{interfaceWidth}\n")
paramFile.write(f"{surfaceTension}\n")
paramFile.write(f"{tau1}\n")
paramFile.write(f"{tau2}\n")
paramFile.write(f"{clMobility}\n")
paramFile.write(f"{saveInterval}\n")
paramFile.write(f"{numSteps}\n")
paramFile.flush()
paramFile.close()

# --- Write partitioned data files ---
os.makedirs('data', exist_ok=True)

ranks = []
starts = []
lengths = []

for a in range(1, PX * PY * PZ + 1):
    rankz = math.ceil(a / (PX * PY))
    ranky = math.ceil((a - (rankz - 1) * PX * PY) / PX)
    rankx = a - (rankz - 1) * PX * PY - (ranky - 1) * PX

    ranks.append((rankx, ranky, rankz))

    # X partition
    if rankx <= TX % PX:
        lengthx = math.ceil(TX / PX)
        startx  = (rankx - 1) * lengthx
    else:
        lengthx = math.floor(TX / PX)
        startx  = (rankx - 1) * lengthx + TX % PX

    # Y partition
    if ranky <= TY % PY:
        lengthy = math.ceil(TY / PY)
        starty  = (ranky - 1) * lengthy
    else:
        lengthy = math.floor(TY / PY)
        starty  = (ranky - 1) * lengthy + TY % PY

    # Z partition
    if rankz <= TZ % PZ:
        lengthz = math.ceil(TZ / PZ)
        startz  = (rankz - 1) * lengthz
    else:
        lengthz = math.floor(TZ / PZ)
        startz  = (rankz - 1) * lengthz + TZ % PZ

    starts.append((startx, starty, startz))
    lengths.append((lengthx, lengthy, lengthz))

    NX = lengthx + 2
    NY = lengthy + 2
    NZ = lengthz + 2

    data = np.zeros((NX, NY, NZ), dtype=np.int32)

    for i in range(1, NX + 1):
        for j in range(1, NY + 1):
            for k in range(1, NZ + 1):
                # Periodic boundary in X
                id_ = startx + i - 1
                if id_ == 0:
                    id_ = TX
                if id_ == TX + 1:
                    id_ = 1

                # Periodic boundary in Y
                jd = starty + j - 1
                if jd == 0:
                    jd = TY
                if jd == TY + 1:
                    jd = 1

                # Periodic boundary in Z
                kd = startz + k - 1
                if kd == 0:
                    kd = TZ
                if kd == TZ + 1:
                    kd = 1

                # Convert to 0-based indexing for numpy
                data[i - 1, j - 1, k - 1] = G[id_ - 1, jd - 1, kd - 1]

    mpirank_str = f'{a - 1:04d}'
    out_filename = f'./data/data{mpirank_str}.dat'
    with open(out_filename, 'w') as fid:
        for i in range(NX):
            for j in range(NY):
                for k in range(NZ):
                    fid.write(f'{int(data[i, j, k])}\n')
