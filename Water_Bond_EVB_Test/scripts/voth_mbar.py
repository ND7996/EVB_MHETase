"""Multistate bridge sampling of mapping windows and per-frame target reweighting.

The likelihood uses every window's sampled counts; the target contains the actual
geometry-dependent off-diagonal energy at each frame. No constant-coupling curve
mixing or interpolation across empty bins is used.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp


def solve(u_kn, counts):
    u=np.asarray(u_kn,dtype=float);counts=np.asarray(counts,dtype=int)
    if u.ndim!=2 or len(counts)!=u.shape[0] or np.any(counts<=0) or counts.sum()!=u.shape[1] or not np.isfinite(u).all():
        raise ValueError('Require finite K-by-N reduced potentials and positive sample counts summing to N.')
    if len(counts)==1:
        denominator=np.log(counts[0])-u[0]
        return {'f':np.array([0.]),'log_denominator':denominator,'overlap':np.ones((1,1)),'converged':True,'gradient_max':0.,'optimizer_message':'Single sampled state.'}
    # Per-frame common shifts cancel from all likelihood ratios.
    shift=u.min(axis=0);v=u-shift
    logn=np.log(counts)
    def objective(x):
        f=np.r_[0.,x]
        scores=logn[:,None]+f[:,None]-v
        normalizer=logsumexp(scores,axis=0)
        probability=np.exp(scores-normalizer)
        return float(normalizer.sum()-np.dot(counts,f)),(probability.sum(axis=1)-counts)[1:]
    result=minimize(objective,np.zeros(len(counts)-1),jac=True,method='BFGS',options={'gtol':1e-7,'maxiter':1000})
    f=np.r_[0.,result.x]
    residual=float(np.max(np.abs(objective(result.x)[1]))) if len(counts)>1 else 0.
    converged=bool(np.isfinite(f).all() and residual<1e-4)
    denominator=logsumexp(logn[:,None]+f[:,None]-u,axis=0)
    w=np.exp(f[:,None]-u-denominator)
    overlap=(w@w.T)*counts[None,:]
    return {'f':f,'log_denominator':denominator,'overlap':overlap,'converged':converged,'gradient_max':residual,'optimizer_message':str(result.message)}


def target_weights(target_reduced_potential, log_denominator):
    logw=-np.asarray(target_reduced_potential)-np.asarray(log_denominator)
    if not np.isfinite(logw).all():raise ValueError('Nonfinite target weights.')
    return np.exp(logw-logsumexp(logw))
