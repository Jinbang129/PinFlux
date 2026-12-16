"""Train the Pin module with site-based early stopping and refitting."""
from pathlib import Path
import hashlib,json,os,random,time
OUT=Path(__file__).resolve().parent
import numpy as np,pandas as pd,torch
from torch import nn
from pin11 import SOIL,PFT,LOW,HIGH,PARAMETERS,predict,validate
torch.set_num_threads(4)
LABEL='GPP_NT_VUT_REF'
RAW=['EVI2_idx','NDWI_idx','SR_Wm2','LST_Day_K','LST_Night_K','VPD_kPa',
     'Precip_1mo','SM_0_100cm']+SOIL+['EVI2_delta_1period','Precip_mm']
QC=['QC_VIIRS_REAL','QC_EVI2_DELTA_DIRECT','QC_LST_VALID','QC_SOIL_VALID','QC_ERA5_VALID','QC_P1_ORIGINAL','SOIL_HAS_DATA']
DEVICE='cuda' if torch.cuda.is_available() else 'cpu'
INIT=np.array([3,.055,20,20,20,2,1.5,.5,3,0,0],dtype=np.float32)

def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8');temporary.replace(path)

def digest(values):
    return hashlib.sha256('\n'.join(sorted(map(str,values))).encode()).hexdigest()

def seed(value):
    random.seed(value);np.random.seed(value);torch.manual_seed(value)
    if torch.cuda.is_available():torch.cuda.manual_seed_all(value)

def arrays(frame,static):
    s=frame[static].to_numpy(np.float32).copy();s[:,:2]=np.log1p(np.maximum(s[:,:2],0))
    d=np.column_stack([np.clip(frame.EVI2_idx,0,1),np.maximum(frame.SR_Wm2,0),
       (frame.LST_Day_K+frame.LST_Night_K)/2-273.15,np.maximum(frame.VPD_kPa,1e-4),
       np.maximum((np.clip(frame.NDWI_idx,-1,1)+1)/2,1e-4),frame.EVI2_delta_1period]).astype(np.float32)
    return s,d,frame[LABEL].to_numpy(np.float32)

class Network(nn.Module):
    def __init__(self,smean,sstd,delta_std):
        super().__init__()
        self.net=nn.Sequential(nn.Linear(len(smean),16),nn.ReLU(),nn.Linear(16,8),nn.ReLU(),nn.Linear(8,11))
        self.register_buffer('smean',torch.tensor(smean));self.register_buffer('sstd',torch.tensor(sstd))
        self.register_buffer('delta_std',torch.tensor(delta_std));self.register_buffer('low',torch.tensor(LOW,dtype=torch.float32));self.register_buffer('high',torch.tensor(HIGH,dtype=torch.float32))
        nn.init.normal_(self.net[-1].weight,std=.01)
        with torch.no_grad():self.net[-1].bias.copy_(torch.tensor(np.log((INIT-LOW)/(HIGH-INIT)),dtype=torch.float32))
    def forward(self,s,d):
        p=self.low+(self.high-self.low)*torch.sigmoid(self.net((s-self.smean)/self.sstd))
        k,eps,tp,cold,hot,d50,pd0,u50,pn,bplus,bminus=p.unbind(1)
        q=torch.tanh(d[:,5]/self.delta_std)
        ratio=((k-.3)/5.7).clamp(1e-6,1-1e-6)
        k=.3+5.7*torch.sigmoid(torch.logit(ratio)+bplus*q.relu()+bminus*(-q).relu())
        sigma=torch.where(d[:,2]<tp,cold,hot)
        light=d[:,1]*(-torch.expm1(-k*d[:,0]))
        eff=eps*torch.exp(-.5*((d[:,2]-tp)/sigma)**2)*torch.sigmoid(-pd0*torch.log(d[:,3]/d50))*torch.sigmoid(pn*torch.log(d[:,4]/u50))
        return torch.stack([light,eff,light*eff],1)

def fit_arrays(s,d,y,fit_indices,tune_indices,folder,epochs=3000,rates=None,seed_value=35):
    seed(seed_value)
    mean=s[fit_indices].mean(0);std=s[fit_indices].std(0);std[std<1e-6]=1
    delta_std=max(float(d[fit_indices,5].std()),1e-6)
    ystd=max(float(y[fit_indices].std()),1e-6)
    model=Network(mean,std,delta_std).to(DEVICE)
    optimizer=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.0001)
    scheduler=torch.optim.lr_scheduler.ReduceLROnPlateau(optimizer,patience=12,factor=.5,min_lr=1e-5)
    ss=torch.tensor(s[fit_indices],device=DEVICE);dd=torch.tensor(d[fit_indices],device=DEVICE);yy=torch.tensor(y[fit_indices],device=DEVICE)
    if tune_indices is not None:
        vs=torch.tensor(s[tune_indices],device=DEVICE);vd=torch.tensor(d[tune_indices],device=DEVICE);vy=torch.tensor(y[tune_indices],device=DEVICE)
    best=float('inf');best_epoch=None;stale=0;history=[];started=time.time()
    for epoch in range(1,epochs+1):
        if rates is not None:
            for group in optimizer.param_groups:group['lr']=rates[epoch-1]
        used_lr=optimizer.param_groups[0]['lr'];model.train();order=torch.randperm(len(fit_indices),device=DEVICE)
        total=0.
        for ids in order.split(2048):
            optimizer.zero_grad(set_to_none=True)
            loss=((model(ss[ids],dd[ids])[:,2]-yy[ids])/ystd).square().mean()
            if not torch.isfinite(loss):raise RuntimeError('Nonfinite training loss.')
            loss.backward();nn.utils.clip_grad_norm_(model.parameters(),5);optimizer.step();total+=float(loss.detach())*len(ids)
        model.eval()
        with torch.no_grad():score=float((model(vs,vd)[:,2]-vy).square().mean()) if tune_indices is not None else total/len(fit_indices)*ystd**2
        history.append({'epoch':epoch,'MSE':score,'learning_rate':used_lr})
        if tune_indices is not None:
            scheduler.step(score)
            if score<best-1e-4:best=score;best_epoch=epoch;stale=0
            else:stale+=1
        if epoch==1 or epoch%50==0:
            progress={'folder':str(folder),'epoch':epoch,'best_epoch':best_epoch,'MSE':score,'elapsed_seconds':round(time.time()-started,1),'device':DEVICE}
            write(folder/'pin_training_progress.json',progress)
        if tune_indices is not None and epoch>=40 and stale>=40:break
    if tune_indices is not None and epoch==epochs and stale<40:raise RuntimeError('The early-stopping criterion was not met within the specified epochs.')
    folder.mkdir(parents=True,exist_ok=True);pd.DataFrame(history).to_csv(folder/'history.csv',index=False)
    selected=best_epoch if tune_indices is not None else epochs
    return model,dict(smean=mean.tolist(),sstd=std.tolist(),delta_std=delta_std),selected,[h['learning_rate'] for h in history[:selected]]
