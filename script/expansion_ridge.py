"""Memory-bounded ordinary Ridge. Choose the smaller normal-equation system."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','4')
os.environ.setdefault('OMP_NUM_THREADS','4')
import numpy as np

def ridge_models(x,y,alphas,rows=None,solver='auto',chunk=512):
    rows=np.arange(len(x)) if rows is None else np.asarray(rows)
    n=len(rows);p=x.shape[1];q=y.shape[1]
    if solver=='auto':solver='dual' if n<p else 'primal'
    if solver=='dual':
        xx=np.asarray(x[rows],dtype=float);yy=np.asarray(y[rows],dtype=float)
        xm=xx.mean(0);ym=yy.mean(0);xx-=xm;yy-=ym
        ev,u=np.linalg.eigh(xx@xx.T);ev=np.maximum(ev,0)
        projection=u.T@yy;left=xx.T@u
    elif solver=='primal':
        sx=np.zeros(p);sy=np.zeros(q);gram=np.zeros((p,p));cross=np.zeros((p,q))
        for pos in range(0,n,chunk):
            ix=rows[pos:pos+chunk]
            xb=np.asarray(x[ix],dtype=float);yb=np.asarray(y[ix],dtype=float)
            if not np.isfinite(xb).all() or not np.isfinite(yb).all():raise ValueError('Nonfinite training data')
            sx+=xb.sum(0);sy+=yb.sum(0);gram+=xb.T@xb;cross+=xb.T@yb
        xm=sx/n;ym=sy/n;gram-=n*np.outer(xm,xm);cross-=n*np.outer(xm,ym)
        gram=(gram+gram.T)/2
        ev,u=np.linalg.eigh(gram);ev=np.maximum(ev,0)
        projection=u.T@cross;left=u
    else:raise ValueError(solver)
    for alpha in alphas:
        b=left@(projection/(ev[:,None]+alpha))
        yield alpha,b,ym-xm@b
