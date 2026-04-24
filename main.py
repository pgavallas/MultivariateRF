import numpy as np
from numpy import linalg as la
from matplotlib import pyplot as plt
from misc_functions import expMattern, nearestPD

"""
Generate multivariate gaussian random fields of bending stiffness matrix components
according to: https://doi.org/10.1016/j.compstruct.2025.119432

required: 

- correlation lengths of each random field
- correlation coefficient matrix between all random fields

"""

# Initial parameters

Lw= 52             # moving window size
step = 1           # moving window step as a fraction of window size
Lx= 150            # domain size x-direction
Ly= 100            # domain size y-direction
p = 1              # Matern smoothness parameter, nu = p + 1/2
n = 8              # Number of random field components
element_size = 10  # (stochastic) element size, usually identical to finite element size


# Load random field data #
filename = 'Data\Params' + str(Lw) + '.txt'
Params = np.loadtxt(filename,delimiter=',')
bx_list = Params[:,2] # list of correlation lengths in x direction for each random field component
by_list = Params[:,3]
mean_list = Params[:,0] # list of means [optional]
sdev_list = Params[:,1] # list of standard deviations [optional]
filename = 'Data\Rcoeff_Lw_' + str(Lw) + '.txt'
rcoeff_matrix = np.loadtxt(filename,delimiter=',')


########################## Generate stochastic element grid ##############################
tol = 0.000001
xc =  np.arange(element_size/2,Lx-element_size/2+tol,element_size/step)  
yc =  np.arange(element_size/2,Ly-element_size/2+tol,element_size/step)  
nw1 = len(xc)
nw2 = len(yc)
nw = nw1*nw2
xc_array,yc_array= np.meshgrid(xc,yc)         # stochastic element grid points
x,y= xc_array.flatten(),yc_array.flatten()

# calculate all distances in matrix form, statistically anisotropic field #
dist_x = np.zeros((nw,nw))
dist_y = np.zeros((nw,nw))
for i in range(0,nw):
    for j in range(0,nw):
        dist_x[i,j]= abs(x[i]-x[j])
        dist_y[i,j]= abs(y[i]-y[j])

############################### Compute correlation matrix based on distance matrix ############################################

Corr_matrix = np.zeros((nw*n,nw*n))

for i in range (0,n):
    Corr_matrix[(i)*nw:(i+1)*nw, (i)*nw:(i+1)*nw] = expMattern(p,dist_x,dist_y,bx_list[i],by_list[i])  # autocorrelation 
    j = i 
    while j < n: 
        Corr_matrix[(i)*nw:(i+1)*nw, (j)*nw:(j+1)*nw] = rcoeff_matrix[i,j]*expMattern(p,dist_x,dist_y,(bx_list[i] + bx_list[j])/2,(by_list[i] + by_list[j]/2)) # cross-correlations
        j= j+1

Corr_matrix = np.triu(Corr_matrix) # Computed matrix is only upper triangular, make it symmetric
Corr_matrix = (Corr_matrix +np.transpose(Corr_matrix)) - np.eye(len(Corr_matrix))* Corr_matrix
Corr_matrix = nearestPD(Corr_matrix) # convert to pos def in case it is not 

############### Compute eigenvalues of correlation matrix and generate RF #################

DC, VC = la.eig(Corr_matrix)    
DC = np.diag(DC) 
UC = np.random.normal(0, 1, n * nw)
RF = np.matmul(VC,np.matmul(np.sqrt(DC),UC)); # standard normal RF containing all individual RFs (8 in this case)

############### Extract individual RFs ########################
RFs = np.zeros((nw,n))
for i in range (0,n):
    RFs[:,i] = RF[(i)*nw:(i+1)*nw] # standard normal random field component
    #RFs[:,i] = mean_list[i] + sdev_list[i]*RFs[:,i] # normal random field component using mean and s.dev from data



A11 = RFs[:,0].reshape((nw2,nw1)) # random field of A11 component in matrix form
A22 = RFs[:,1].reshape((nw2,nw1))
D11 = RFs[:,4].reshape((nw2,nw1))
X = xc_array # corresponding x coordinates in matrix form
Y = yc_array

plt.subplot(1, 3, 1)  # 1 row, 3 columns, first position
plt.imshow(A11)
plt.axis('off')  
plt.title("A11") 
plt.subplot(1, 3, 2)  
plt.imshow(A22) 
plt.axis('off')  
plt.title("A22") 
plt.subplot(1, 3, 3)  
plt.axis('off')  
plt.title("D11") 
plt.imshow(D11) 

# A11 and D11 are highly correlated, hence the similarity



plt.show()
