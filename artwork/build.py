from angular_plot import F12
from engine import *
from structural import F02,F03
from mechanisms import F06,F07,F08,S01
from comparisons import F09,F11
from archiveplots import F10,S02,S03
from timings import S07,S08
from projection_plots import F04,F05
from workflow import GA
from workflow_f01 import F01
from calibration_plot import S04
from tail_plot import S05
from application_plot import S06
quantitative=[F02,F04,F05,F06,F07,F08,F09,F10,F11,F12,S01,S02,S03,S04,S05,S06,S07,S08]
diagrams=[F01,F03,GA]
if __name__=='__main__':
 wanted=sys.argv[1:] or ['quantitative']
 for fn in quantitative+diagrams:
  if fn.__name__ in wanted or ('quantitative'in wanted and fn in quantitative)or ('powerpoint'in wanted and fn in diagrams)or 'all'in wanted:fn()
