from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
def summarize(group):
    return pd.Series({'records':len(group),'median_source_nodes':group.source_nodes.median(),
      'median_interior_nodes':group.interior_nodes.median(),'median_positive_nodes':group.positive_nodes.median(),
      'median_positive_payload_ratio':group.positive_payload_ratio.median(),
      'p90_positive_payload_ratio':group.positive_payload_ratio.quantile(.9),
      'median_direct_moment_payload_ratio':group.direct_moment_payload_ratio.median(),
      'max_positive_relative_error':group.max_positive_relative_error.max(),
      'max_direct_moment_relative_error':group.max_direct_moment_relative_error.max(),
      'max_pure3_relative_error':group.max_pure3_relative_error.max(),
      'max_pure5_relative_error':group.max_pure5_relative_error.max(),
      'median_max_scalar3_relative_error':group.max_scalar3_relative_error.median(),
      'median_max_scalar5_relative_error':group.max_scalar5_relative_error.median(),
      'max_scalar3_relative_error':group.max_scalar3_relative_error.max(),
      'max_scalar5_relative_error':group.max_scalar5_relative_error.max(),
      'median_interior_cycle_count_fraction':group.interior_cycle_count_fraction.median()})
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--stage-root',type=Path,default=Path(__file__).resolve().parents[2]);a=ap.parse_args()
    out=a.stage_root/'results'/'archive'/'full';d=pd.read_csv(out/'domain_summary.csv');qc=pd.read_csv(out/'record_qc.csv')
    for label,keys in [('overall',['a0','rho']),('dlc',['dlc','a0','rho']),('stratum',['stratum_id','dlc','a0','rho'])]:
        result=d.groupby(keys,sort=True,dropna=False).apply(summarize,include_groups=False).reset_index()
        result.to_csv(out/f'{label}_domain_summary.csv',index=False)
    info={'analysis':'Normalized My spectrum-shape diagnostics for the 11.5 m simulated loading archive.',
          'record_count':len(qc),'dlc_count':qc.dlc.nunique(),'stratum_count':qc.stratum_id.nunique(),
          'domain_count':len(d),'query_count':len(pd.read_csv(out/'query_results.csv',usecols=['run_id'])),
          'range_support_min_median_max':[int(qc.support_count.min()),float(qc.support_count.median()),int(qc.support_count.max())],
          'half_cycle_rows_min_median_max':[int(qc.half_cycle_rows.min()),float(qc.half_cycle_rows.median()),int(qc.half_cycle_rows.max())],
          'max_positive_relative_error':float(d.max_positive_relative_error.max()),'max_direct_moment_relative_error':float(d.max_direct_moment_relative_error.max()),
          'max_pure3_relative_error':float(d.max_pure3_relative_error.max()),'max_pure5_relative_error':float(d.max_pure5_relative_error.max()),
          'max_count_relative_error':float(d.count_relative_error.max()),
          'negative_payload_weights':int(d.negative_payload_weights.sum()),
          'positive_payload_ratio_min_median_max':[float(d.positive_payload_ratio.min()),float(d.positive_payload_ratio.median()),float(d.positive_payload_ratio.max())],
          'direct_moment_payload_ratio_min_median_max':[float(d.direct_moment_payload_ratio.min()),float(d.direct_moment_payload_ratio.median()),float(d.direct_moment_payload_ratio.max())]}
    (out/'archive_results_summary.json').write_text(json.dumps(info,indent=2),encoding='utf8')
    print(json.dumps(info,indent=2))
if __name__=='__main__':main()
