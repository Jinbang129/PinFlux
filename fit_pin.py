"""Fit Main and Fallback Pin networks for the eight-step PinFlux workflow.

Each population uses site-based folds and a separate early-stopping subset.
The final networks use all records in the corresponding fitting population.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import pin_fit as fit
import numpy as np
import pandas as pd
import torch
from pin11 import SOIL, PFT, LOW, HIGH, PARAMETERS, validate, predict

HERE = Path(__file__).resolve().parent
BASE = HERE / 'Tower0920_261216_Step3_Main.csv'
WORKFLOW = 'Tower0920_261216'
EXPECTED = {
    "development": [
        81417,
        "c07a0b77958fe9c911b79cf880ed386f2f18590fad04de7f127fd0b25747eb1c",
        "e6688a317a1c2894d7f3cabd8aa9e91453ca4d95f34e3012fc2e58dfa9e4a6d3"
    ],
    "independent_test": [
        93817,
        "a4136bfd4c834df9c51c9facf7c6aa90c7e2e5c059b21e590350296256a239b5",
        "a72b874495412bfc9d37a5db98f8791d478b600330888ab4985ac6dd13e35c7d"
    ],
    "record_split": [
        84859,
        "7b6f5dccf6323ae50d0624ffc14194896b7943fc81f9e8d2c9ffa51dcae63aaa",
        "bf19714c7367b10990c1e2109cd025c82d4c166b915385591e0ded34cf48bca5"
    ],
    "production": [
        106008,
        "1d7b48788757e0b943507cfbccec8565f505b407201c2486639e41c285500252",
        "8cbb7efaa63eb558a870b4e7c110760b4c5572c73fe633d2848b95eec62890e4"
    ],
    "temporal_2013": [
        5754,
        "d23f9d6c511cedc952e620090630f768bc2c1b3558c798fce3031a7a2c56e6e7",
        "0aa1f416e19ff9cd527132445140427fb3f857468dd0638068bf7cd57e7fe787"
    ],
    "temporal_2014": [
        12051,
        "e843018cc4da2252151b43837a926fb8be15570c2f059b5da3ea078f0e50bd1a",
        "bae26e5b424aa053963c560f92db51f3e342df7be6b6aa9387b83cfc38bd8ed1"
    ],
    "temporal_2015": [
        18725,
        "708e3e5510daa616d5467383fbe3ea49a1a785ee3e78ab1eb06ac08517964ead",
        "2f4bf4c8f410f23ff3357e0766cf872190f39c7b5a2699269140c559a145cb45"
    ],
    "temporal_2016": [
        25769,
        "e460cde244b64a2d3729e0fcbae0b11b97356da20f0691460088501a533eb278",
        "0bbce9c00b8322264092e45e0be09928df80cc65be9b6708270b066bd4ad4e6a"
    ],
    "temporal_2017": [
        33507,
        "042c0ae8fb57ec6c8d2fd811895550ca46de7f094297dca53cb8811a4466acbc",
        "0980d181044d04a3c8de1631ad01c88710cc99042a551eb27aef3047532f4751"
    ],
    "temporal_2018": [
        41297,
        "52a8c6a2806c66459e2d933ef682808dc188cc102de81f828a7ef0082a4ac502",
        "0b6c7ac62e6fd4c23f5470ad30ab155aa03bf9b5e64677942be4db33bf8fec88"
    ],
    "temporal_2019": [
        49531,
        "735df8702df246aae3e2921c9ce1dce9046becea2a4f79f5557e18b507ffc5e9",
        "6b66af14b7d3dedd11be46bd27ecb7933e458abedddf5df44941d8b761708b3b"
    ],
    "temporal_2020": [
        59015,
        "cee863552c22bb08bcf2940b5cc8c76e264e66a47d86f2350b0454db5ac1bfbe",
        "1adf95250d4ede477aa02c3bed0c7378db795fc1b62fd01e21d6e8d2f9e51765"
    ],
    "temporal_2021": [
        68545,
        "24661b42c2ac3ab011712b9f9260ddefdceadb95db5b579a319d877d31caf28c",
        "01c9bc6444337307b56c94c34e4d9903244dc74cff2a58278f12d2a9b10fd36d"
    ],
    "temporal_2022": [
        77475,
        "cae371d5dff20195c208c19ff0fca29a9f26a2f3fbba19476b6ede973dacaaed",
        "e8d1e8f421c994eec40744640f79e15c948aae2b45f8481f5b6a50e96fdf0797"
    ],
    "temporal_2023": [
        86015,
        "535c2096ba48d7e0d617f49ab013d619cde4e13c0ca7a990d4afc13dd7e0083c",
        "f3f528f41475dac9f01addb630c00b71342fb05cd624dbec98ef6eb2d774ecf7"
    ],
    "temporal_2024": [
        95004,
        "4cf95c6a043c7bd9c2c5b3d8366a5b29496b0fd44c8ed186bbf6fd562575c395",
        "5d769633db343cb047c02a32b8afe7ee027e917658fdd32feec5309ce5e4c187"
    ],
    "temporal_2025": [
        104388,
        "c411aa1433cb4df0d11082a510c6ea56abfcea290dced6c4b54f08fdc6418824",
        "8cbb7efaa63eb558a870b4e7c110760b4c5572c73fe633d2848b95eec62890e4"
    ]
}
RRP_HASH = EXPECTED['record_split'][1]
PERIODS = ['temporal_' + str(y) for y in range(2013, 2026)]
PURPOSES = ['record_split', 'development'] + PERIODS + ['independent_test', 'production']
ROUTES = ['Main', 'Fallback']
ID = '_source_feature_id'



def read_pool(path):
    data = pd.read_csv(path, dtype={ID: str, 'site_id': str})
    names = ['', 'ENF', 'EBF', 'DNF', 'DBF', 'MF', 'CSH', 'OSH', 'WSA',
             'SAV', 'GRA', 'WET', 'CRO', 'URB', 'CVM']
    code = data.IGBP_code_used.map({n: k for k,n in enumerate(names) if k not in (0,13)})
    keep = (data.IGBP_source.eq('SITE') & code.notna() & data.NEE_VUT_REF_QC.ge(.90)
            & data[fit.QC].eq(1).all(axis=1) & data.Precip_1mo.gt(-9998))
    main = data.loc[keep].copy()
    main['Tower_IGBP'] = code.loc[keep].astype(int)
    main['Model_Route'] = 'Main'
    for name in PFT:
        main[name] = main.Tower_IGBP.eq(int(name.split('_')[1])).astype(int)
    if (main[[ID,'site_id','row_key','Split_Group','Start_Date']].isna().any().any()
            or main[ID].duplicated().any() or main.row_key.duplicated().any()
            or not np.isfinite(main[fit.RAW + PFT + [fit.LABEL]].to_numpy(float)).all()):
        raise ValueError('Missing values or duplicate keys')
    if (main.groupby('site_id').Split_Group.nunique().max() != 1
            or main.groupby('site_id').Tower_IGBP.nunique().max() != 1):
        raise ValueError('Tower assignment changed')
    for group, count, sites in [(0,81417,441), (2,12400,58), (1,12191,58)]:
        g = main[main.Split_Group.eq(group)]
        if len(g) != count or g.site_id.nunique() != sites or g.Tower_IGBP.nunique() != 13:
            raise ValueError('Site or record counts differ from the study partitions.')
    if len(main) != 106008 or fit.digest(main[ID]) != EXPECTED['production'][1]:
        raise ValueError('Unexpected source records')
    return main.sort_values(ID).reset_index(drop=True)

def select(main, purpose, draws):
    if purpose == 'record_split':
        r = pd.read_csv(draws, dtype={ID: str})
        if (r[ID].duplicated().any() or r[ID].isna().any() or not r.rrp_seed.eq(8).all()
                or not r.rrp_test.isin([0, 1]).all()):
            raise ValueError('Invalid Earth Engine record assignments.')
        flags = main[ID].map(r.set_index(ID).rrp_test)
        if flags.isna().any() or flags.nunique() != 2:
            raise ValueError('Incomplete Step 4 assignments')
        train = main[flags.eq(0)]
        if (len(main) != 106008 or fit.digest(train[ID]) != RRP_HASH):
            raise ValueError('Training records differ from the Step 4 partition.')
    elif purpose in PERIODS:
        cutoff = purpose[-4:] + '-01-01'
        train = main[main.Start_Date.lt(cutoff)]
        if not main.Start_Date.between(cutoff, '2025-12-31').any():
            raise ValueError('No future test records')
    elif purpose == 'development':
        train = main[main.Split_Group.eq(0)]
    elif purpose == 'independent_test':
        train = main[main.Split_Group.isin([0, 2])]
    elif purpose == 'production':
        train = main
    else:
        raise ValueError(purpose)
    return train.reset_index(drop=True)


def site_order(sites, prefix):
    return sorted(sites, key=lambda site: hashlib.sha256((prefix + site).encode()).hexdigest())


def fold_indices(train):
    ordered = site_order(train.site_id.unique(), 'S3fold35|')
    if len(ordered) < 5:
        raise ValueError('Fewer than five training sites')
    assignment = train.site_id.map({s: i % 5 for i, s in enumerate(ordered)}).to_numpy()
    for fold in range(5):
        outer = np.flatnonzero(assignment != fold)
        held = np.flatnonzero(assignment == fold)
        sites = site_order(train.iloc[outer].site_id.unique(), f'tune35_{fold}|')
        tune_sites = set(sites[:max(1, len(sites) // 5)])
        mask = train.iloc[outer].site_id.isin(tune_sites).to_numpy()
        yield fold, outer[~mask], outer[mask], outer, held


def describe(train, purpose):
    rows = []
    held_sites = set()
    for k, inner, tune, outer, held in fold_indices(train):
        a, b, c = [set(train.iloc[i].site_id) for i in (inner, tune, held)]
        if (a & b or a & c or b & c or held_sites & c or len(outer) + len(held) != len(train)
                or set(np.concatenate([inner, tune])) != set(outer)):
            raise ValueError('Overlapping site subsets')
        held_sites.update(c)
        rows.append(dict(seed=35+k, fit=len(inner), early_stop=len(tune), outer_refit=len(outer),
                         holdout=len(held), early_stop_sites=len(b), holdout_sites=len(c),
                         holdout_sha256=fit.digest(train.iloc[held][ID])))
    if held_sites != set(train.site_id) or sum(r['holdout'] for r in rows) != len(train):
        raise ValueError('Unevaluated site or row')
    return dict(fit_purpose=purpose, fit_records_sha256=fit.digest(train[ID]),
                fit_sites_sha256=fit.digest(held_sites), fitted_rows=len(train), sites=len(held_sites),
                folds=rows)


def weights(route, model, scaler, epochs):
    spec = dict(route=route, static_inputs=SOIL + (PFT if route == 'Main' else []),
                param_names=PARAMETERS, param_lower=LOW.tolist(), param_upper=HIGH.tolist(),
                layers=[dict(weight=m.weight.detach().cpu().tolist(), bias=m.bias.detach().cpu().tolist())
                        for m in model.net if isinstance(m, torch.nn.Linear)],
                scaler=scaler, selected_epochs=epochs)
    return validate(spec, require_provenance=False)


def check_parity(model, spec, frame, s, d):
    with torch.no_grad():
        ref = model(torch.tensor(s, device=fit.DEVICE), torch.tensor(d, device=fit.DEVICE)).cpu().numpy()
    actual = predict(spec, frame)
    if not np.allclose(ref, actual, atol=1e-4, rtol=1e-5):
        raise ValueError('PyTorch and NumPy differ')
    return float(np.abs(ref - actual).max())


def run_folds(train, plan, route, folder):
    static = SOIL + (PFT if route == 'Main' else [])
    s, d, y = fit.arrays(train, static)
    for k, inner, tune, outer, held in fold_indices(train):
        seed = 35 + k
        work = folder / route / f'fold{k}'
        done = work / 'verified.json'
        key = dict(route=route, fit_purpose=plan['fit_purpose'], fit_records_sha256=plan['fit_records_sha256'],
                   **plan['folds'][k])
        if done.exists():
            verify_fold(done, key)
            continue
        pilot, _, epochs, rates = fit.fit_arrays(s, d, y, inner, tune, work/'pilot', seed_value=seed)
        del pilot
        model, scaler, _, _ = fit.fit_arrays(s, d, y, outer, None, work/'refit', epochs, rates, seed)
        spec = weights(route, model, scaler, epochs)
        error = check_parity(model, spec, train.iloc[held], s[held], d[held])
        fit.write(work/'outer.json', dict(spec, fold=k, seed=seed, rates=rates,
                  outer_fit_sha256=fit.digest(train.iloc[outer][ID])))
        fit.write(done, dict(key, parity_max_abs=error, selected_epochs=epochs,
                  outer_sha256=hashlib.sha256((work/'outer.json').read_bytes()).hexdigest()))
        del model


def verify_fold(path, expected):
    receipt = json.loads(path.read_text())
    if (any(receipt.get(k) != v for k, v in expected.items())
            or receipt['outer_sha256'] != hashlib.sha256((path.parent/'outer.json').read_bytes()).hexdigest()):
        raise ValueError('Mismatched fold or changed training population')



def full_refit(train, plan, folder):
    purpose = plan['fit_purpose']
    prefix = 'noaa21_fixed_vnp_pin11|' if purpose == 'development' else 'PIN261215|' + purpose + '|'
    ordered = site_order(train.site_id.unique(), prefix)
    tune_sites = ordered[:max(1, len(ordered)//5)]
    mask = train.site_id.isin(tune_sites).to_numpy()
    inner, tune = np.flatnonzero(~mask), np.flatnonzero(mask)
    if not len(inner) or not len(tune):
        raise ValueError('Insufficient sites for internal early stopping')
    destination = folder / 'final'
    rule = dict(fit_purpose=purpose, fit_records_sha256=plan['fit_records_sha256'],
                early_stopping_sites=tune_sites, seed=35)
    rows = []
    for route in ROUTES:
        for k, fold in enumerate(plan['folds']):
            key = dict(route=route, fit_purpose=plan['fit_purpose'],
                       fit_records_sha256=plan['fit_records_sha256'], **fold)
            verify_fold(folder/route/f'fold{k}'/'verified.json', key)
        s, d, y = fit.arrays(train, SOIL + (PFT if route == 'Main' else []))
        pilot, _, epochs, rates = fit.fit_arrays(s, d, y, inner, tune, destination/route/'pilot',
                                               seed_value=35)
        del pilot
        if not (len(rates) == epochs and 1 <= epochs <= 3000 and rates[0] == .001
                and np.isfinite(rates).all() and min(rates) >= 1e-5 and max(rates) <= .001):
            raise ValueError('Invalid pilot history')
        rule[route] = dict(epochs=epochs, rates=rates)
        model, scaler, _, replay = fit.fit_arrays(s, d, y, np.arange(len(train)), None,
                                               destination/route/'refit', epochs, rates, 35)
        if replay != rates:
            raise ValueError('Final refit did not replay the selected trajectory')
        spec = weights(route, model, scaler, epochs)
        spec['numpy_torch_max_abs_difference'] = check_parity(model, spec, train.iloc[:256], s[:256], d[:256])
        spec.update({k: plan[k] for k in ('fit_purpose','fit_records_sha256','fit_sites_sha256','fitted_rows')})
        spec.update(training_sensor='Suomi-NPP', pin_outer_folds=5, deployment_rule='dataset_specific_final_refit')
        spec.update(workflow=WORKFLOW, tower_field='IGBP_code_used',
                    schedule_rule='internal_site_pilot_full_replay')
        if plan['fit_purpose'] == 'record_split':
            spec['record_seed'] = 8
        validate(spec)
        fit.write(destination/route/'model.json', spec)
        rows.append([plan['fit_purpose'], route, json.dumps(spec, separators=(',', ':'), allow_nan=False)])
    fit.write(destination/'schedule.json', rule)
    with (destination/('Pin11_parameters_'+plan['fit_purpose']+'.csv')).open('w', encoding='utf-8', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['fit_purpose','route','spec_json'])
        writer.writerows(rows)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--baseline', type=Path, default=BASE)
    ap.add_argument('--split', type=Path, help='CSV with the Step 4 record assignments')
    ap.add_argument('--purpose', choices=PURPOSES+['all'], default='all')
    ap.add_argument('--fit', action='store_true', help='Run site folds, final pilot and full refit')
    ap.add_argument('--output', type=Path, default=HERE/'local_pin')
    args = ap.parse_args()
    main_rows = read_pool(args.baseline)
    digest = hashlib.sha256(args.baseline.read_bytes()).hexdigest()
    plans = {}
    for purpose in PURPOSES if args.purpose=='all' else [args.purpose]:
        train = select(main_rows, purpose, args.split or args.baseline)
        plan = describe(train, purpose)
        if [len(train), plan['fit_records_sha256'], plan['fit_sites_sha256']] != EXPECTED[purpose]:
            raise ValueError('Unexpected fitting records or sites for '+purpose)
        plans[purpose] = plan
        folder = args.output / WORKFLOW / digest[:12] / purpose / plan['fit_records_sha256'][:12]
        fit.write(folder/'membership.json', plan)
        print(f"{purpose}   {plan['fitted_rows']:,} records   {plan['sites']} sites")
        if args.fit:
            for route in ROUTES:
                run_folds(train, plan, route, folder)
            full_refit(train, plan, folder)
    fit.write(args.output/WORKFLOW/digest[:12]/('membership_'+args.purpose+'.json'), plans)

if __name__ == '__main__':
    main()
