"""Summarise independent simulation replications, reporting MC standard errors."""
import argparse
import json
import numpy as np

def summary(path,L):
    values=np.loadtxt(path,skiprows=1,delimiter=',')
    n,d=values.shape
    area=L*L
    mean=values.mean(axis=0)
    centred=values-mean
    covariance=centred.T@centred/((n-1)*area)
    # Multivariate fourth-moment plug-in standard error of each sample covariance.
    products=centred[:,:,None]*centred[:,None,:]
    se=products.std(axis=0,ddof=1)*n/((n-1)*np.sqrt(n)*area)
    return dict(replicates=n, side=L,mean_density=(mean/area).tolist(),
                mean_density_se=(np.sqrt(covariance.diagonal()/(area*n))).tolist(),
                covariance_per_area=covariance.tolist(),covariance_per_area_se=se.tolist())

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('files',nargs='+',help='pairs of CSV path and side')
    args=parser.parse_args()
    print(json.dumps([summary(args.files[i],float(args.files[i+1])) for i in range(0,len(args.files),2)],indent=2))
