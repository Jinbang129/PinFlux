"""Evaluate the Pin response functions from fitted network parameters."""
import math
import numpy as np

PARAMETERS = ['canopy_k','epsilon_potential','Topt_LSTproxy','sigma_cold',
              'sigma_hot','D50','VPD_power','NDWI_U50','NDWI_power',
              'phenology_positive_coefficient','phenology_negative_coefficient']
SOIL = ['SOC_30cm','Nitrogen_30cm','Texture_30cm','ELEV_m']
PFT = ['IGBP_'+str(i) for i in list(range(1,13))+[14]]
LOW = np.array([.3,.005,0,5,5,.3,.5,.025,1,-1,-1],dtype=float)
HIGH = np.array([6,.15,40,35,35,5,4,.975,6,1,1],dtype=float)
DYNAMIC = ['EVI2_idx','SR_Wm2','LST_Day_K','LST_Night_K',
           'VPD_kPa','NDWI_idx','EVI2_delta_1period']

def validate(spec, route=None, require_provenance=True):
    route = route or spec['route']
    expected = SOIL + (PFT if route == 'Main' else [])
    if route not in ['Main','Fallback'] or spec['static_inputs'] != expected:
        raise ValueError('Unexpected route/static inputs; fallback must contain no PFT.')
    if spec['param_names'] != PARAMETERS:
        raise ValueError('Expected eleven Pin response parameters.')
    if not np.allclose(spec['param_lower'],LOW,atol=1e-7) or not np.allclose(spec['param_upper'],HIGH,atol=1e-7):
        raise ValueError('Parameter bounds differ from the eleven-parameter model.')
    widths = [len(expected),16,8,11]
    if len(spec['layers']) != 3:
        raise ValueError('Expected three affine layers.')
    for i, layer in enumerate(spec['layers']):
        if np.shape(layer['weight']) != (widths[i+1],widths[i]) or np.shape(layer['bias']) != (widths[i+1],):
            raise ValueError('Network layer shape mismatch.')
    mean=np.asarray(spec['scaler']['smean']); std=np.asarray(spec['scaler']['sstd'])
    if mean.shape != (len(expected),) or std.shape != mean.shape or not np.isfinite(mean).all() or not np.isfinite(std).all() or (std<=0).any():
        raise ValueError('Invalid fitting-subset static normalization.')
    delta_std=float(spec['scaler']['delta_std'])
    if not math.isfinite(delta_std) or delta_std<=0:
        raise ValueError('Missing fitting-subset delta EVI2 scale.')
    if require_provenance:
        if spec.get('deployment_rule') != 'dataset_specific_final_refit' or not spec.get('fit_purpose'):
            raise ValueError('Expected a documented final refit')
        if spec.get('pin_outer_folds') != 5 or spec.get('training_sensor') != 'Suomi-NPP':
            raise ValueError('The training sensor or number of folds differs from the study design.')
        if not spec.get('fit_records_sha256') or not spec.get('fit_sites_sha256'):
            raise ValueError('Expected training record and site digests')
    return spec

def sigmoid(x):
    return 1/(1+np.exp(-np.clip(x,-700,700)))

def predict(spec, frame):
    validate(spec,require_provenance=False)
    x=frame[spec['static_inputs']].to_numpy(dtype=float).copy()
    x[:,:2]=np.log1p(np.maximum(x[:,:2],0))
    x=(x-np.asarray(spec['scaler']['smean']))/np.asarray(spec['scaler']['sstd'])
    for i,layer in enumerate(spec['layers']):
        x=x@np.asarray(layer['weight']).T+np.asarray(layer['bias'])
        if i<2: x=np.maximum(x,0)
    parameters=LOW+(HIGH-LOW)*sigmoid(x)
    k,eps,topt,cold,hot,d50,vpd_power,u50,water_power,bplus,bminus=parameters.T
    e=np.clip(frame['EVI2_idx'].to_numpy(float),0,1)
    radiation=np.maximum(frame['SR_Wm2'].to_numpy(float),0)
    temp=(frame['LST_Day_K'].to_numpy(float)+frame['LST_Night_K'].to_numpy(float))/2-273.15
    vpd=np.maximum(frame['VPD_kPa'].to_numpy(float),1e-4)
    moisture=np.maximum((np.clip(frame['NDWI_idx'].to_numpy(float),-1,1)+1)/2,1e-4)
    q=np.tanh(frame['EVI2_delta_1period'].to_numpy(float)/spec['scaler']['delta_std'])
    shift=bplus*np.maximum(q,0)+bminus*np.maximum(-q,0)
    ratio=np.clip((k-.3)/5.7,1e-6,1-1e-6)
    effective_k=.3+5.7*sigmoid(np.log(ratio/(1-ratio))+shift)
    light=radiation*(-np.expm1(-effective_k*e))
    sigma=np.where(temp<topt,cold,hot)
    efficiency=eps*np.exp(-.5*((temp-topt)/sigma)**2)*sigmoid(-vpd_power*np.log(vpd/d50))*sigmoid(water_power*np.log(moisture/u50))
    result=np.column_stack([light,efficiency,light*efficiency])
    if not np.isfinite(result).all(): raise ValueError('Nonfinite Pin features.')
    return result
