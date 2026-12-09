"""Exact two-block Ridge with unpenalized intercept and macro-group validation.

Eliminate the chemical block using its eigensystem, then solve the small
state Schur complement. Validation scores use sufficient statistics.
"""
import numpy as np

def block_grid(x,y,train,validation,validation_groups,state_columns,state_alphas,drug_alphas):
    p=x.shape[1];q=y.shape[1];sc=np.asarray(state_columns);dc=np.setdiff1d(np.arange(p),sc)
    n=len(train);sx=np.zeros(p);sy=np.zeros(q);gram=np.zeros((p,p));cross=np.zeros((p,q))
    for start in range(0,n,512):
        ix=train[start:start+512];xx=np.asarray(x[ix],float);yy=np.asarray(y[ix],float)
        assert np.isfinite(xx).all() and np.isfinite(yy).all()
        sx+=xx.sum(0);sy+=yy.sum(0);gram+=xx.T@xx;cross+=xx.T@yy
    xm=sx/n;ym=sy/n;gram-=n*np.outer(xm,xm);cross-=n*np.outer(xm,ym)
    ss=gram[np.ix_(sc,sc)];sd=gram[np.ix_(sc,dc)];dd=gram[np.ix_(dc,dc)]
    ys=cross[sc];yd=cross[dc]
    vx=np.asarray(x[validation],float)-xm;vy=np.asarray(y[validation],float)-ym
    assert np.isfinite(vy).all(), 'Use complete RNA targets for sufficient-statistic selection'
    groups,inverse,counts=np.unique(validation_groups,return_inverse=True,return_counts=True)
    weights=1.0/(len(groups)*counts[inverse]*q)
    def finish(aa,da,h,c0,v,r,schur,rhs):
        ev,u=np.linalg.eigh((schur+schur.T)/2);ev=np.maximum(ev,0);project=u.T@rhs
        vg=v.T@(v*weights[:,None]);vr=v.T@(r*weights[:,None]);constant=np.sum(r*r*weights[:,None])
        for a in aa:
            bs=u@(project/(ev[:,None]+a));b=np.zeros((p,q));b[sc]=bs
            if da is not None:b[dc]=c0-h@bs
            score=float(constant-2*np.sum(bs*vr)+np.sum(bs*(vg@bs)))
            yield a,da,b,ym-xm@b,score
    yield from finish(state_alphas,None,None,None,vx[:,sc],vy,ss,ys)
    if not len(dc):return
    ev,u=np.linalg.eigh((dd+dd.T)/2);ev=np.maximum(ev,0);us=u.T@sd.T;uy=u.T@yd
    for da in drug_alphas:
        h=u@(us/(ev[:,None]+da));c0=u@(uy/(ev[:,None]+da))
        schur=ss-sd@h;rhs=ys-sd@c0
        v=vx[:,sc]-vx[:,dc]@h;r=vy-vx[:,dc]@c0
        yield from finish(state_alphas,da,h,c0,v,r,schur,rhs)
