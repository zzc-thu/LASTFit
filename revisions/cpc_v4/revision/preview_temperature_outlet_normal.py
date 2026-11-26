"""Three-method preview with the user-specified normal-to-outlet head condition.

The normal condition is a reconstruction assumption, not a measured derivative
from the scanned reference. It applies to the near-wall return heads only.
The calculated result and the lower/incoming arms are not forced horizontal.
"""
from pathlib import Path
import sys
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'revision'))
import refit_temperature_whole_outlet as h
h.BASE=R/'results/temperature_whole_outlet'
h.OUT=R/'results/temperature_outlet_normal_preview'
h.ORTHOGONAL_HEAD=True
h.DIAGNOSTIC_NAME='temperature_outlet_normal_source_check.png'
if __name__=='__main__':h.main()
