"""CPU folding operators. Distances in 4 kb bins. Output is natural log O/E."""
from functools import lru_cache
import torch
from torch import nn
import torch.nn.functional as F
from torch.nn.utils.parametrizations import spectral_norm
from p1_common import G, K, SCALES, require


def nb(count, log_mu, size=8.):
    """NLL up to terms independent of mu for fixed dispersion."""
    return (count+size)*torch.logaddexp(log_mu,log_mu.new_tensor(size).log())-count*log_mu


def pchip_knots(log_p):
    """Fritsch-Butland monotone cubic interpolation on log distance."""
    x = torch.arange(1,log_p.size(1)+1,device=log_p.device,dtype=log_p.dtype).log()
    h = x.diff()
    slope = log_p.diff(dim=1)/h
    a,b = slope[:,:-1],slope[:,1:]
    w1,w2 = 2*h[1:]+h[:-1],h[1:]+2*h[:-1]
    same = (a*b)>0
    mid = (w1+w2)*a*b/torch.where(same,w1*b+w2*a,1.)
    def end(a,b,h,k):
        v = ((2*h+k)*a-h*b)/(h+k)
        return torch.where(v*a<=0,0.,torch.where((a*b<0)&(v.abs()>3*a.abs()),3*a,v))
    left = end(slope[:,:1],slope[:,1:2],h[0],h[1])
    right = end(slope[:,-1:],slope[:,-2:-1],h[-1],h[-2])
    m = torch.cat((left,torch.where(same,mid,0.),right),1)
    delta = log_p.diff(dim=1)
    c1, right_tangent = h*m[:,:-1], h*m[:,1:]
    c2 = 3*delta-2*c1-right_tangent
    c3 = c1+right_tangent-2*delta
    i,j = indices(128,log_p.device)
    baseline = log_p.index_select(1,j-i-1) if log_p.size(1)>=127 else None
    return log_p,x,h,h.reciprocal(),m,left,c1,c2,c3,baseline


class _Pchip(torch.autograd.Function):
    """The empirical curve is fixed. Save just dy/dd for the distance VJP."""
    @staticmethod
    def forward(ctx,d,knots):
        lp,x,h,inv_h,_,left,c1,c2,c3,_ = knots
        idx = (d.long()-1).clamp_(0,len(x)-2)
        safe = d.clamp_min(.001)
        tx = safe.log()
        # Divide as in the reference so roundoff cannot move a clamp endpoint.
        raw = (tx-x[idx])/h[idx]
        t = raw.clamp(0,1)
        a,b,c = (v.gather(1,idx) for v in (c1,c2,c3))
        y = ((c*t+b)*t+a)*t+lp.gather(1,idx)
        y = torch.where(raw>=1,lp.gather(1,idx+1),y)
        if ctx.needs_input_grad[0]:
            slope = ((3*c*t+2*b)*t+a)*inv_h[idx]
            # torch.clamp includes both endpoints. Below bin 1 the separate
            # linear log-distance tail remains active down to d == .001.
            slope = slope.masked_fill((raw<0)|(raw>1),0)+left*(tx<=0)
            ctx.save_for_backward((slope/safe).masked_fill_(d<.001,0))
        return y+tx.clamp_max(0)*left

    @staticmethod
    def backward(ctx,grad):
        return grad*ctx.saved_tensors[0],None


def pchip(log_p,d):
    knots = log_p if isinstance(log_p,tuple) else pchip_knots(log_p)
    if not knots[0].requires_grad:
        return _Pchip.apply(d.flatten(1),knots).reshape_as(d)
    # Compatibility path for callers that differentiate the curve itself.
    log_p,x,h,_,m,left = knots[:6]
    i = (d.long()-1).clamp(0,len(x)-2)
    def at(v,k=0):
        return v.gather(1,(i+k).flatten(1)).reshape_as(d)
    tx = d.clamp_min(.001).log()
    t = ((tx-x[i])/h[i]).clamp(0,1)
    y = at(log_p)+(at(log_p,1)-at(log_p))*t.square()*(3-2*t)
    y = y+h[i]*t*(1-t)*((1-t)*at(m)-t*at(m,1))
    return y+tx.clamp_max(0)*left.reshape(-1,*([1]*(d.ndim-1)))


def distance(step):
    coord = F.pad(step.cumsum(1)[:,:-1],(1,0))
    return (coord[:,None,:]-coord[:,:,None]).abs()


@lru_cache(maxsize=32)
@torch.inference_mode(False)
def indices(n,device):
    return tuple(torch.triu_indices(n,n,1,device=device))


def symmetric(upper,diag):
    i,j = indices(diag.size(1),diag.device)
    full = torch.diag_embed(diag)
    full[:,i,j] = full[:,j,i] = upper
    return full


def prefix(step):
    return F.pad(step.cumsum(1)[:,:-1],(1,0))


def difference(coord,i,j):
    return coord.index_select(1,j)-coord.index_select(1,i)


def stopping(load,receive,wall,decay=1.,packed=False):
    n = wall.size(1)
    i,j = indices(n,wall.device)
    w = prefix(wall)
    # Center before exponentiation. Keep both factors (and their gradients)
    # well within double range. For exceptional spans use only nonpositive
    # exponents, never evaluate a dangerous unused branch of torch.where.
    if not torch.isfinite(w).all():
        w = prefix(wall.double())
    centered = (w.double()-w[:,n//2:n//2+1].double())*decay
    if centered.abs().amax() > 600 or (wall<0).any():
        kernel = (-difference(w.double(),i,j).abs()*decay).exp()
    else:
        kernel = centered.exp().index_select(1,i)*(-centered).exp().index_select(1,j)
    kernel = kernel.to(load.dtype)
    upper = (load.index_select(1,i)*receive.index_select(1,j)*kernel+
             load.index_select(1,j)*receive.index_select(1,i)*kernel)
    diag = 2*(load*receive)
    return (upper,diag) if packed else symmetric(upper,diag)


@lru_cache(maxsize=32)
@torch.inference_mode(False)
def tiles(n,device):
    # A block row against its suffix avoids both the full square and an
    # [batch,8128,channels] gather. Only strict upper entries leave the tile.
    result = []
    for start in range(0,n,32):
        stop = min(n,start+32)
        i,j = torch.triu_indices(stop-start,n-start,1,device=device)
        result.append((start,stop,i*(n-start)+j))
    return result


def dot_upper(a,b,both=False):
    pairs,diag = [],[]
    for start,stop,idx in tiles(a.size(1),a.device):
        block = a[:,start:stop]@b[:,start:].mT
        if both:
            block = block+b[:,start:stop]@a[:,start:].mT
        pairs.append(block.flatten(1).index_select(1,idx))
        diag.append(block.diagonal(dim1=1,dim2=2))
    return torch.cat(pairs,1),torch.cat(diag,1)


def pair(v):
    return v@v.mT


class Operator(nn.Module):
    def __init__(self,mode="M2"):
        super().__init__()
        self.mode = mode
        c = 128
        self.stem = nn.Conv1d(G+2*K,c,1)
        self.blocks = nn.ModuleList(nn.Sequential(
            nn.Conv1d(c,c,3,dilation=d,padding=d),nn.GroupNorm(8,c),nn.SiLU())
            for d in [1,2,4,8,16,32])
        if mode=="M1":
            self.black = nn.Linear(c,c)
            self.refine = nn.Sequential(nn.Conv2d(1,4,3,padding=1),nn.SiLU(),
                                        nn.Conv2d(4,1,3,padding=1))
        else:
            self.mono = nn.Parameter(torch.full((6,8),-2.))
            self.scale = nn.Parameter(torch.full((8,),-2.))
            self.base = nn.Parameter(torch.tensor(-2.))
            self.kernel = nn.Linear(c,12)
            self.alpha = nn.Parameter(torch.full((8,),-2.))
            self.project = spectral_norm(nn.Linear(c,80,bias=False))
            self.form = spectral_norm(nn.Linear(80,80,bias=False))

    def compact(self,features):
        h = F.softplus(features@F.softplus(self.mono))
        return .95*torch.sigmoid(h@F.softplus(self.scale)+self.base)

    def forward(self,x,log_p,margin=32,details=False,packed=False):
        g,e,mask = x.split((G,K,K),-1)
        if self.mode=="M0":
            mask = torch.zeros_like(mask)
        e = torch.where(mask.bool(),e,0.)
        z = self.stem(torch.cat((g,e,mask),-1).transpose(1,2))
        for block in self.blocks:
            z = z+block(z)
        sl = slice(margin,-margin or None)
        z,g,e = z.transpose(1,2)[:,sl],g[:,sl],e[:,sl]
        if self.mode=="M1":
            score = (self.black(z)@z.mT)/128
            score = score + self.refine(score[:,None]).squeeze(1)
            # The 3x3 refinement needs both directed neighborhoods.
            if packed and not details:
                i,j = indices(z.size(1),z.device)
                return (score[:,i,j]+score[:,j,i])/2,score.diagonal(dim1=1,dim2=2)
            return (score+score.mT)/2
        pars = self.kernel(z)
        length = g[:,:,0].clamp(.01,1.)
        eta = (torch.zeros_like(length) if self.mode=="-compaction" else
               self.compact(torch.cat((e[:,:,3:7],g[:,:,1:3]),-1)))
        ell = length*(1-eta)
        n = z.size(1)
        i,j = indices(n,z.device)
        dist = difference(prefix(ell),i,j)
        knots = log_p if isinstance(log_p,tuple) else pchip_knots(log_p)
        baseline = knots[-1] if n==128 else knots[0].index_select(1,j-i-1)
        metric = pchip(knots,dist)-baseline
        bridge = stripe = wall = residual = 0.
        bd = sd = rd = 0.
        if details or self.mode!="-PcG":
            # Positive features and a Laplace envelope preserve PSD by the Schur product.
            h = F.softplus(pars[:,:,:8])*F.softplus(self.alpha).sqrt()*e[:,:,2:3].clamp_min(0)
            bridge,bd = dot_upper(h,h)
            bridge = bridge*torch.exp(-dist/48.)
        if details or self.mode!="-extr":
            active = F.softplus(e[:,:,0]+e[:,:,1]+e[:,:,7])
            load = active*torch.sigmoid(pars[:,:,8])
            receive = torch.sigmoid(pars[:,:,9]+g[:,:,9])
            barrier = F.softplus(pars[:,:,10]+g[:,:,7]+g[:,:,8]+e[:,:,1])*.025
            stripe,sd = stopping(load,receive,barrier,packed=True)
        if details or self.mode!="-wall":
            wall = difference(prefix(.01*F.softplus(pars[:,:,11]+g[:,:,13])),i,j)
        if details or self.mode!="-res":
            u = self.project(z)
            r,diag = dot_upper(self.form(u),u,both=True)
            residual,rd = .5*torch.tanh(r/160),.5*torch.tanh(diag/160)
        if details:
            return dict(eta=eta,ell=ell,phi=-symmetric(bridge,bd),
                        stripe=symmetric(stripe,sd),residual=symmetric(residual,rd))
        upper = metric+bridge+stripe-wall+residual
        diag = bd+sd+rd
        return (upper,diag) if packed else symmetric(upper,diag)


def diamonds(matrix):
    """Mean multiscale diamond pools for 2-D or batched 3-D square matrices."""
    require(matrix.ndim in (2, 3) and matrix.shape[-1] == matrix.shape[-2], "diamond matrix shape")
    n = matrix.shape[-1]
    i = torch.arange(1, n, device=matrix.device)
    s = torch.as_tensor(SCALES, device=matrix.device, dtype=i.dtype)[:, None]
    a, b = (i - s).clamp_min(0), (i + s).clamp_max(n)
    cs = F.pad(matrix.cumsum(-2, dtype=torch.float64).cumsum(-1), (1, 0, 1, 0))
    diag = cs[..., i, i].unsqueeze(-2)
    total = cs[..., i, b] - cs[..., a, b] - diag + cs[..., a, i]
    area = (i - a) * (b - i)
    out = total / area
    return out.to(matrix.dtype) if matrix.is_floating_point() else out


@lru_cache(maxsize=32)
@torch.inference_mode(False)
def corners(n,device):
    i = torch.arange(1,n,device=device)
    s = torch.as_tensor(SCALES,device=device)[:,None]
    a,b = (i-s).clamp_min(0),(i+s).clamp_max(n)
    area = (i-a)*(b-i)
    ids = torch.stack((i*(n+1)+b,a*(n+1)+b,((n+2)*i).expand_as(a),a*(n+1)+i))
    row,col = indices(n,device)
    return row*n+col,ids.flatten(),area


class _Diamonds(torch.autograd.Function):
    @staticmethod
    def forward(ctx,upper,n):
        ctx.n = n
        idx,ids,area = corners(n,upper.device)
        b = upper.size(0)
        square = upper.new_zeros(b,n*n).index_copy_(1,idx,upper).view(b,n,n)
        cs = F.pad(square.cumsum(1,dtype=torch.float64).cumsum(2),(1,0,1,0))
        a,c,d,e = cs.flatten(1).index_select(1,ids).view(b,4,*area.shape).unbind(1)
        return ((a-c-d+e)/area).to(upper.dtype)

    @staticmethod
    def backward(ctx,grad):
        n,b = ctx.n,grad.size(0)
        idx,ids,area = corners(n,grad.device)
        g = (grad.double()/area).flatten(1)
        acc = g.new_zeros(b,(n+1)**2)
        acc.index_add_(1,ids,torch.cat((g,-g,-g,g),1))
        cs = acc.view(b,n+1,n+1)[:,1:,1:].flip((1,2)).cumsum(2).cumsum(1)
        return cs.flip((1,2)).flatten(1).index_select(1,idx).to(grad.dtype),None


def diamonds_triu(upper,n=128):
    return _Diamonds.apply(upper,n)


def objective(response,counts,offset,mask,log1p_obs=None):
    logmu = response+offset
    nll = nb(counts[mask],logmu[mask]).mean()
    pool = diamonds_triu if response.ndim==2 and response.size(1)==8128 else diamonds
    if log1p_obs is None:
        with torch.no_grad():
            log1p_obs = pool(counts*mask).clamp_min(0).log1p()
    model = pool(logmu.clamp_max(16).exp()*mask)
    insulation = (torch.log1p(model.clamp_min(0))-log1p_obs).abs().mean()
    return nll+.1*insulation
