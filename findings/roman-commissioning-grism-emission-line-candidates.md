---
id: roman-commissioning-grism-emission-line-candidates
name: 18 emission-line candidates in Roman's PFAC grism field
batch_count: 18
short_description: 18 sources with a strong emission line (S/N>=6) in Roman PFAC grism stacks; tentative H-alpha or [OIII] identifications
claim: 'In the PFAC deep field (program 1088 grism, 2026-10-17), a frozen line-excess search of 1,673 stacked bright sources (F158 18.0-22.5) finds 23 objects passing all pre-set cuts, of which 18 are new after removing 2 pixel-edge neighbour traces, 1 SIMBAD-known AGN and 2 control-sample objects. The strongest (Roman J173621.0+730715.5, F158 19.46) has a 104-sigma line at 1213 nm with flux 2.4e-15 erg/s/cm2 and a clean continuum (extracted/catalogue fnu 0.99); most lines are consistent with H-alpha at z=0.6-1.8 or [OIII] at z=1.4-2.5, but redshifts are tentative (single-line identifications, +-10 nm wavelength tolerance).'
claim_type: new discovery
status: candidate
kind: emission-line-galaxy-candidates
moving: false
discoverer: '@pmcao, Anna Cao, Alex Cao'
discovered_date: '2026-12-12'
viewer: data-plot
images:
  cutouts:
  - src: findings/assets/roman-commissioning-grism-emission-line-candidates/cut_pfac_004661.webp
    label: 'pfac_004661 median 2-D grism cut (16 exposures, 2026-10-17): vertical continuum trace and horizontal emission knot at the 1213 nm rows; cross-dispersion centre +2 px'
  - src: findings/assets/roman-commissioning-grism-emission-line-candidates/cut_pfac_026233.webp
    label: 'pfac_026233 median 2-D grism cut (10 exposures): emission knot at the 1381 nm rows with a second fainter knot about 30 nm blueward'
  cutout_label: 'Rectified grism cutouts (rows = wavelength, columns = cross-dispersion offset from predicted trace; trace at column 20)'
  fov_arcsec: 4.5
  scale_label: 'Rows span about 220 nm; columns span 41 px (4.5 arcsec)'
  figure: findings/assets/roman-commissioning-grism-emission-line-candidates/spectra_top3.webp
  figure_caption: 'Continuum-subtracted line-sum spectra (black, 1e-17 erg/s/cm2) and S/N (red) for the three strongest candidates, stacked over 10-20 grism exposures each; wavelength accuracy about 2-4 nm.'
coords:
  ra_deg: 264.08761891123936
  dec_deg: 73.12097888664181
  epoch_mjd: 61330.50
identifiers:
- Roman J173621.0+730715.5
- Roman J173642.5+730239.3
- Roman J173734.5+732412.0
- Roman J173735.1+732349.8
- Roman J173637.9+725952.5
- Roman J173616.0+730215.5
- Roman J173701.0+732132.5
- Roman J173726.5+732413.7
- Roman J173721.0+732345.9
- Roman J173625.2+732007.8
- Roman J173633.2+731242.2
- Roman J173654.9+730427.9
- Roman J173643.6+731846.2
- Roman J173721.3+731928.4
- Roman J173620.9+731915.0
- Roman J173728.5+732411.6
- Roman J173707.3+731957.5
- Roman J173540.4+730416.0
- Roman programs 1088 (grism) and 1084 (prism, PFAC field)
summary_rows:
- label: searched
  value: 1,673 stacked sources
  dim: '39,154 sources with F158 18.0-22.5 in the PFAC master catalogue; 3,180 with >=8 cached grism frames; 1,673 with >=3 frames on usable detectors (WFI01-03)'
- label: pass frozen cuts
  value: 23 (18 new)
  dim: 'max S/N>=6, cmag>21, continuum ratio 0.6-1.7, both time halves >=2.5 sigma, >=8 frames, peak above all blank offsets; 577 objects reach S/N>=6 before the other cuts'
- label: controls at same cuts
  value: 3 of 152
  dim: 'gal_033351, gal_094014, vstar_033379 in the control sample (all also in the candidate sample); anti-line (min<=-6 sigma) in 422 of 1,673 candidates and 39 of 152 controls'
- label: injection recovery
  value: '51% at 1.6e-16 erg/s/cm2 (S/N>=6)'
  dim: 'pixel injections at 2,4,8,16e-17: recovery 2.7%, 2.7%, 3.5%, 51% (n~1,620 each); recovered/injected flux 0.98 at all fluxes; median sigma 3.41e-17'
- label: wavelength accuracy
  value: 2-4 nm
  dim: 'leave-one-out MAD of t_ref 2.0-3.9 px (k=1.02-1.10 nm/px) on WFI01-03; other detectors excluded (see Evidence)'
viewer_data:
  export_pill: 18 PFAC grism emission-line candidates
  plot:
    mode: scatter
    x_label: 'Wavelength (micron)'
    y_label: 'Continuum-subtracted line-sum flux (1e-17 erg/s/cm2), 5 nm bins'
    legend_pos: top-left
    series: [{"label":"Roman J173621.0+730715.5 (pfac_004661) line 1213 nm","style":"line","points":[[1.002,-11.82],[1.008,4.91],[1.012,3.61],[1.018,6.58],[1.022,7.86],[1.028,4.82],[1.032,1.45],[1.038,-1.94],[1.042,-6.5],[1.048,-9.51],[1.052,-0.1],[1.058,3.04],[1.062,6.75],[1.067,6.23],[1.073,4.44],[1.077,5.35],[1.083,0.36],[1.087,-0.43],[1.093,-2.94],[1.097,-5.01],[1.103,0.66],[1.107,2.51],[1.113,0.73],[1.117,0.4],[1.123,3.37],[1.127,-0.02],[1.133,0.29],[1.137,-1.14],[1.143,-7.91],[1.147,-6.38],[1.153,0.46],[1.157,-0.57],[1.163,2.22],[1.167,1.25],[1.173,0.26],[1.177,-7.3],[1.183,-4.68],[1.188,-7.36],[1.192,-8.39],[1.198,-3.34],[1.202,1.2],[1.208,43.4],[1.212,197.66],[1.218,96.59],[1.222,82.98],[1.228,39.32],[1.232,7.52],[1.238,-1.88],[1.242,-4.91],[1.248,-7.8],[1.252,-7.23],[1.258,-4.39],[1.262,-0.29],[1.268,-1.24],[1.272,-1.31],[1.278,-3.47],[1.282,-2.5],[1.288,-1.76],[1.292,1.16],[1.298,0.94],[1.302,2.11],[1.308,2.94],[1.312,2.63],[1.317,0.98],[1.323,0.42],[1.327,1.12],[1.333,1.39],[1.337,0.23],[1.343,-2.44],[1.347,-1.96],[1.353,0.27],[1.357,1.14],[1.363,0.9],[1.367,1.11],[1.373,-1.97],[1.377,-1.43],[1.383,-0.36],[1.387,2.33],[1.393,-0.25],[1.397,0.1],[1.403,1.22],[1.407,3.38],[1.413,2.15],[1.417,-0.19],[1.423,-2.49],[1.427,-3.65],[1.433,-1.06],[1.438,-1.13],[1.442,-0.86],[1.448,0.67],[1.452,3.62],[1.458,1.81],[1.462,0.34],[1.468,-1.24],[1.472,-2.75],[1.478,-4.07],[1.482,-3.75],[1.488,-2.12],[1.492,-1.71],[1.498,0.19],[1.502,0.77],[1.508,1.7],[1.512,1.35],[1.518,1.41],[1.522,-0.17],[1.528,-0.18],[1.532,-0.57],[1.538,-2.0],[1.542,-3.22],[1.548,-0.33],[1.552,0.93],[1.558,0.6],[1.562,-0.72],[1.567,0.56],[1.573,2.84],[1.577,1.9],[1.583,-0.62],[1.587,1.17],[1.593,1.39],[1.597,-0.07],[1.603,0.85],[1.607,-1.37],[1.613,-2.38],[1.617,0.73],[1.623,1.25],[1.627,1.31],[1.633,-1.71],[1.637,1.32],[1.643,2.84],[1.647,0.68],[1.653,1.34],[1.657,-1.61],[1.663,-3.36],[1.667,-3.31],[1.673,-2.28],[1.677,-0.71],[1.683,2.19],[1.688,4.0],[1.692,0.32],[1.698,-0.44],[1.702,-2.92],[1.708,-3.33],[1.712,-1.49],[1.718,1.21],[1.722,0.43],[1.728,2.82],[1.732,3.27],[1.738,0.57],[1.742,-2.0],[1.748,-1.31],[1.752,1.13],[1.758,1.59],[1.762,-2.54],[1.768,-0.85],[1.772,-1.22],[1.778,-5.01],[1.782,-1.2],[1.788,-4.14],[1.792,-1.99],[1.798,1.57],[1.802,1.0],[1.808,-2.84],[1.812,-2.7],[1.817,0.46],[1.823,1.71],[1.827,3.01],[1.833,1.83],[1.837,-0.01],[1.843,3.24],[1.847,0.42],[1.853,-2.18],[1.857,-2.31],[1.863,-0.6],[1.867,-2.02],[1.873,-0.7],[1.877,1.14],[1.883,2.39],[1.887,0.06],[1.893,0.61],[1.897,1.04],[1.903,0.35],[1.907,6.64],[1.913,9.44],[1.917,19.62],[1.923,9.32],[1.927,-47.94],[1.933,-113.73]]},{"label":"Roman J173642.5+730239.3 (pfac_018176) line 1445 nm","style":"line","points":[[1.002,-1.95],[1.008,0.68],[1.012,2.62],[1.018,1.75],[1.022,5.09],[1.028,1.18],[1.032,1.36],[1.038,4.85],[1.042,2.16],[1.048,-5.13],[1.052,-2.92],[1.058,2.02],[1.062,-2.02],[1.067,-1.78],[1.073,-3.47],[1.077,-1.19],[1.083,0.6],[1.087,0.49],[1.093,1.17],[1.097,0.83],[1.103,2.21],[1.107,5.11],[1.113,4.69],[1.117,1.95],[1.123,0.15],[1.127,0.1],[1.133,-3.7],[1.137,-6.52],[1.143,-6.23],[1.147,-3.67],[1.153,-6.5],[1.157,-7.1],[1.163,-3.16],[1.167,1.87],[1.173,10.04],[1.177,11.86],[1.183,6.54],[1.188,1.89],[1.192,0.06],[1.198,0.49],[1.202,1.4],[1.208,-2.68],[1.212,-1.2],[1.218,0.27],[1.222,0.52],[1.228,0.11],[1.232,0.63],[1.238,-0.55],[1.242,-1.99],[1.248,-1.59],[1.252,-3.35],[1.258,-1.24],[1.262,0.48],[1.268,-2.83],[1.272,-1.37],[1.278,-0.01],[1.282,-2.25],[1.288,-2.65],[1.292,-0.61],[1.298,-0.46],[1.302,1.86],[1.308,4.2],[1.312,2.49],[1.317,1.02],[1.323,-0.02],[1.327,0.2],[1.333,1.76],[1.337,-0.29],[1.343,-0.25],[1.347,-0.07],[1.353,-1.59],[1.357,-1.09],[1.363,1.53],[1.367,1.51],[1.373,-1.33],[1.377,-3.99],[1.383,-3.92],[1.387,-2.3],[1.393,-3.16],[1.397,-5.18],[1.403,-5.08],[1.407,-1.96],[1.413,2.04],[1.417,1.45],[1.423,-1.49],[1.427,-3.31],[1.433,3.35],[1.438,12.66],[1.442,78.79],[1.448,71.84],[1.452,12.07],[1.458,6.66],[1.462,3.08],[1.468,-3.05],[1.472,-4.8],[1.478,-6.48],[1.482,-5.44],[1.488,-3.85],[1.492,-2.69],[1.498,-1.13],[1.502,0.65],[1.508,-0.09],[1.512,1.28],[1.518,1.41],[1.522,-0.12],[1.528,-1.48],[1.532,-1.69],[1.538,-1.88],[1.542,-2.27],[1.548,-2.39],[1.552,-1.65],[1.558,1.52],[1.562,4.45],[1.567,4.22],[1.573,3.25],[1.577,0.35],[1.583,0.74],[1.587,0.57],[1.593,-0.62],[1.597,-3.97],[1.603,-4.86],[1.607,-3.01],[1.613,-1.45],[1.617,-0.43],[1.623,0.75],[1.627,4.95],[1.633,4.45],[1.637,0.94],[1.643,-0.67],[1.647,-0.96],[1.653,0.66],[1.657,0.74],[1.663,2.88],[1.667,1.33],[1.673,2.09],[1.677,-0.3],[1.683,-1.51],[1.688,-0.66],[1.692,2.2],[1.698,1.09],[1.702,-0.17],[1.708,0.35],[1.712,1.06],[1.718,-0.66],[1.722,-1.36],[1.728,-2.22],[1.732,-0.99],[1.738,0.25],[1.742,-0.39],[1.748,-2.32],[1.752,-3.77],[1.758,-2.59],[1.762,1.79],[1.768,3.25],[1.772,1.82],[1.778,2.3],[1.782,3.94],[1.788,2.64],[1.792,0.65],[1.798,-3.12],[1.802,-3.37],[1.808,-3.36],[1.812,-1.56],[1.817,-3.16],[1.823,-2.43],[1.827,0.25],[1.833,-0.02],[1.837,1.01],[1.843,1.81],[1.847,2.37],[1.853,-0.53],[1.857,-5.18],[1.863,-4.77],[1.867,-2.72],[1.873,0.31],[1.877,2.34],[1.883,1.3],[1.887,-3.33],[1.893,-3.03],[1.897,2.25],[1.903,3.9],[1.907,7.81],[1.913,6.46],[1.917,6.65],[1.923,0.04],[1.927,-22.2],[1.933,-107.77]]},{"label":"Roman J173734.5+732412.0 (pfac_007237) line 1586 nm","style":"line","points":[[1.002,-18.97],[1.008,2.43],[1.012,9.9],[1.018,9.67],[1.022,13.21],[1.028,15.25],[1.032,2.29],[1.038,-3.81],[1.042,-5.82],[1.048,1.55],[1.052,4.33],[1.058,0.9],[1.062,-6.37],[1.067,-2.89],[1.073,0.76],[1.077,-5.45],[1.083,-4.17],[1.087,6.09],[1.093,13.79],[1.097,15.38],[1.103,15.01],[1.107,4.04],[1.113,0.31],[1.117,1.01],[1.123,-0.32],[1.127,-3.67],[1.133,-10.86],[1.137,-5.29],[1.143,-5.66],[1.147,-3.69],[1.153,-5.14],[1.157,-1.53],[1.163,0.39],[1.167,-0.19],[1.173,-0.65],[1.177,2.7],[1.183,3.78],[1.188,4.05],[1.192,5.26],[1.198,-1.4],[1.202,-5.12],[1.208,-5.2],[1.212,-5.46],[1.218,-1.77],[1.222,3.16],[1.228,2.92],[1.232,3.41],[1.238,3.2],[1.242,0.39],[1.248,-1.46],[1.252,-1.09],[1.258,-0.78],[1.262,1.92],[1.268,20.83],[1.272,14.04],[1.278,1.47],[1.282,-0.28],[1.288,-2.32],[1.292,-2.9],[1.298,-0.64],[1.302,-1.55],[1.308,-4.77],[1.312,-4.48],[1.317,1.18],[1.323,2.29],[1.327,1.21],[1.333,0.54],[1.337,3.08],[1.343,4.57],[1.347,0.66],[1.353,0.99],[1.357,0.84],[1.363,0.51],[1.367,-0.07],[1.373,2.29],[1.377,1.34],[1.383,3.17],[1.387,-0.4],[1.393,-3.61],[1.397,-2.14],[1.403,3.26],[1.407,3.52],[1.413,-0.65],[1.417,-2.05],[1.423,-0.78],[1.427,-1.08],[1.433,-1.55],[1.438,-3.88],[1.442,-3.5],[1.448,-0.58],[1.452,2.8],[1.458,4.44],[1.462,4.58],[1.468,2.04],[1.472,0.75],[1.478,-2.32],[1.482,-3.79],[1.488,-2.85],[1.492,0.44],[1.498,-1.45],[1.502,-3.39],[1.508,-5.65],[1.512,-4.29],[1.518,1.78],[1.522,4.84],[1.528,-0.16],[1.532,-6.74],[1.538,-10.6],[1.542,-11.59],[1.548,-15.65],[1.552,-12.25],[1.558,14.89],[1.562,25.66],[1.567,19.07],[1.573,0.66],[1.577,18.71],[1.583,59.48],[1.587,72.15],[1.593,63.31],[1.597,37.2],[1.603,7.05],[1.607,-9.72],[1.613,-13.29],[1.617,-11.74],[1.623,-7.51],[1.627,-5.47],[1.633,-5.0],[1.637,-1.75],[1.643,-2.48],[1.647,-1.96],[1.653,-1.75],[1.657,-6.48],[1.663,-6.91],[1.667,-5.87],[1.673,-2.91],[1.677,-2.14],[1.683,-6.28],[1.688,3.43],[1.692,2.73],[1.698,0.29],[1.702,-0.29],[1.708,0.77],[1.712,0.39],[1.718,-0.99],[1.722,-4.36],[1.728,-4.81],[1.732,-3.7],[1.738,-0.91],[1.742,0.18],[1.748,3.34],[1.752,0.13],[1.758,1.73],[1.762,3.03],[1.768,4.8],[1.772,8.59],[1.778,12.64],[1.782,7.12],[1.788,5.91],[1.792,6.72],[1.798,-3.25],[1.802,-5.58],[1.808,-3.42],[1.812,-4.97],[1.817,-5.13],[1.823,0.42],[1.827,7.23],[1.833,8.26],[1.837,8.09],[1.843,3.55],[1.847,3.46],[1.853,0.48],[1.857,0.88],[1.863,0.64],[1.867,-2.34],[1.873,-1.76],[1.877,-1.09],[1.883,0.42],[1.887,3.43],[1.893,5.88],[1.897,9.97],[1.903,12.97],[1.907,14.06],[1.913,7.39],[1.917,-13.0],[1.923,-112.84],[1.927,-223.87]]},{"label":"Roman J173735.1+732349.8 (pfac_026233) line 1381 nm","style":"line","points":[[1.002,2.02],[1.008,7.29],[1.012,-0.99],[1.018,2.03],[1.022,-1.57],[1.028,-3.59],[1.032,-2.53],[1.038,-6.82],[1.042,-7.58],[1.048,-1.68],[1.052,8.09],[1.058,8.05],[1.062,4.4],[1.067,4.42],[1.073,-1.86],[1.077,-11.34],[1.083,-13.9],[1.087,-14.96],[1.093,-1.18],[1.097,6.34],[1.103,5.22],[1.107,0.43],[1.113,-4.3],[1.117,-3.32],[1.123,0.58],[1.127,2.78],[1.133,3.93],[1.137,1.66],[1.143,0.48],[1.147,6.96],[1.153,4.74],[1.157,2.05],[1.163,2.16],[1.167,1.82],[1.173,-3.38],[1.177,-1.97],[1.183,-1.38],[1.188,1.57],[1.192,5.12],[1.198,0.16],[1.202,-0.04],[1.208,1.62],[1.212,-0.27],[1.218,-7.41],[1.222,-7.6],[1.228,-4.48],[1.232,-1.82],[1.238,-0.26],[1.242,3.4],[1.248,4.76],[1.252,7.09],[1.258,6.8],[1.262,6.09],[1.268,3.43],[1.272,-0.7],[1.278,-0.14],[1.282,-6.94],[1.288,-12.42],[1.292,-5.44],[1.298,-1.71],[1.302,2.97],[1.308,-1.18],[1.312,-5.65],[1.317,-5.08],[1.323,-4.38],[1.327,-12.22],[1.333,-10.67],[1.337,-3.54],[1.343,10.19],[1.347,17.45],[1.353,13.93],[1.357,-3.42],[1.363,11.82],[1.367,41.87],[1.373,128.15],[1.377,213.49],[1.383,67.98],[1.387,35.72],[1.393,-1.73],[1.397,-15.24],[1.403,-11.66],[1.407,-6.26],[1.413,-5.87],[1.417,-7.95],[1.423,-7.57],[1.427,-6.82],[1.433,-1.83],[1.438,-1.06],[1.442,-1.76],[1.448,-1.05],[1.452,0.16],[1.458,1.37],[1.462,-0.94],[1.468,-1.25],[1.472,-1.55],[1.478,0.08],[1.482,1.31],[1.488,0.83],[1.492,1.47],[1.498,3.64],[1.502,6.19],[1.508,6.22],[1.512,5.23],[1.518,0.77],[1.522,-3.13],[1.528,-5.16],[1.532,-6.28],[1.538,-4.91],[1.542,3.57],[1.548,2.64],[1.552,0.48],[1.558,-1.12],[1.562,-0.18],[1.567,0.82],[1.573,2.18],[1.577,1.71],[1.583,1.57],[1.587,-0.34],[1.593,1.5],[1.597,3.74],[1.603,4.58],[1.607,2.03],[1.613,6.56],[1.617,1.07],[1.623,-6.01],[1.627,-1.19],[1.633,1.81],[1.637,1.86],[1.643,1.6],[1.647,3.08],[1.653,5.21],[1.657,3.31],[1.663,1.87],[1.667,3.44],[1.673,4.43],[1.677,2.42],[1.683,-0.54],[1.688,-2.92],[1.692,-4.79],[1.698,-5.09],[1.702,-1.17],[1.708,2.64],[1.712,0.08],[1.718,-3.05],[1.722,-0.15],[1.728,0.79],[1.732,-1.76],[1.738,2.22],[1.742,0.74],[1.748,-1.16],[1.752,3.2],[1.758,3.33],[1.762,6.07],[1.768,2.52],[1.772,-0.48],[1.778,-0.36],[1.782,3.72],[1.788,6.36],[1.792,-1.95],[1.798,-5.45],[1.802,-2.26],[1.808,1.66],[1.812,3.38],[1.817,2.66],[1.823,-1.14],[1.827,-3.04],[1.833,-1.02],[1.837,-2.54],[1.843,-1.38],[1.847,1.54],[1.853,-2.35],[1.857,1.08],[1.863,-1.26],[1.867,-2.8],[1.873,-3.23],[1.877,3.04],[1.883,4.55],[1.887,4.56],[1.893,3.71],[1.897,-1.05],[1.903,-4.73],[1.907,-9.43],[1.913,-24.48],[1.917,-44.27],[1.923,-41.33],[1.927,-18.47]]},{"label":"Roman J173637.9+725952.5 (pfac_010943) line 1239 nm","style":"line","points":[[1.002,-6.51],[1.008,10.15],[1.012,12.14],[1.018,6.5],[1.022,7.69],[1.028,12.93],[1.032,7.2],[1.038,5.29],[1.042,-7.38],[1.048,-6.53],[1.052,-12.93],[1.058,-11.99],[1.062,2.37],[1.067,8.86],[1.073,2.7],[1.077,-2.02],[1.083,1.6],[1.087,5.9],[1.093,7.18],[1.097,6.09],[1.103,0.71],[1.107,7.52],[1.113,5.25],[1.117,-0.7],[1.123,-3.25],[1.127,-0.55],[1.133,-1.04],[1.137,-3.26],[1.143,-4.55],[1.147,-2.47],[1.153,-2.15],[1.157,-0.69],[1.163,-1.73],[1.167,-1.63],[1.173,-1.78],[1.177,0.21],[1.183,1.51],[1.188,0.85],[1.192,-4.02],[1.198,-6.83],[1.202,1.17],[1.208,-0.17],[1.212,-4.98],[1.218,-7.46],[1.222,-3.01],[1.228,12.02],[1.232,64.64],[1.238,133.03],[1.242,127.7],[1.248,25.59],[1.252,-4.17],[1.258,-10.64],[1.262,-10.04],[1.268,-8.75],[1.272,-7.21],[1.278,-7.55],[1.282,-5.64],[1.288,-1.39],[1.292,-2.61],[1.298,-0.14],[1.302,0.14],[1.308,-0.56],[1.312,-0.47],[1.317,1.53],[1.323,1.11],[1.327,-0.68],[1.333,1.57],[1.337,4.43],[1.343,3.59],[1.347,3.63],[1.353,5.99],[1.357,10.31],[1.363,-4.6],[1.367,-2.43],[1.373,-1.13],[1.377,-4.23],[1.383,-5.89],[1.387,-7.43],[1.393,-8.36],[1.397,-1.84],[1.403,2.86],[1.407,4.02],[1.413,4.44],[1.417,5.23],[1.423,1.16],[1.427,-0.29],[1.433,-0.09],[1.438,-1.05],[1.442,-0.97],[1.448,-1.42],[1.452,-1.72],[1.458,-0.82],[1.462,-0.58],[1.468,-0.3],[1.472,0.44],[1.478,0.64],[1.482,-2.26],[1.488,-3.51],[1.492,0.36],[1.498,0.91],[1.502,0.76],[1.508,0.05],[1.512,0.03],[1.518,-0.23],[1.522,1.97],[1.528,2.27],[1.532,3.3],[1.538,3.71],[1.542,1.43],[1.548,1.64],[1.552,5.3],[1.558,3.31],[1.562,-0.13],[1.567,-1.75],[1.573,-0.48],[1.577,-3.0],[1.583,-3.67],[1.587,-4.72],[1.593,-2.71],[1.597,-2.32],[1.603,-2.12],[1.607,-4.96],[1.613,-5.14],[1.617,-1.04],[1.623,2.36],[1.627,3.19],[1.633,3.81],[1.637,3.12],[1.643,1.46],[1.647,5.46],[1.653,5.79],[1.657,0.83],[1.663,0.31],[1.667,1.69],[1.673,3.42],[1.677,0.22],[1.683,-3.68],[1.688,-3.0],[1.692,-2.72],[1.698,-3.64],[1.702,-4.43],[1.708,-3.35],[1.712,-2.82],[1.718,-6.07],[1.722,-6.76],[1.728,-4.19],[1.732,2.34],[1.738,8.0],[1.742,8.73],[1.748,8.0],[1.752,3.36],[1.758,1.19],[1.762,2.49],[1.768,0.61],[1.772,0.83],[1.778,1.68],[1.782,0.65],[1.788,-0.94],[1.792,-0.85],[1.798,-2.97],[1.802,-6.4],[1.808,-4.34],[1.812,-2.3],[1.817,-7.86],[1.823,-5.74],[1.827,-2.81],[1.833,-0.95],[1.837,5.83],[1.843,4.05],[1.847,4.66],[1.853,1.58],[1.857,0.47],[1.863,2.15],[1.867,2.04],[1.873,0.43],[1.877,-1.9],[1.883,1.15],[1.887,2.8],[1.893,3.36],[1.897,3.63],[1.903,2.23],[1.907,-0.32],[1.913,-2.72],[1.917,6.78],[1.923,12.33],[1.927,3.17],[1.933,-6.94]]}]
reproduce:
  command: sh findings/code/roman-commissioning-grism-emission-line-candidates/run_all.sh
  files:
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/passers_table.csv
    label: All 23 objects passing the frozen cuts with verdicts (18 new, 2 pixel-edge rejects, 1 SIMBAD-known AGN, 2 control-sample objects), positions, magnitudes, line fluxes, cmag, continuum ratios, sizes, dates
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/candidates_all_merged.csv
    label: Every stacked candidate (1,673) with the frozen statistic and cut inputs
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/injection_recovery.csv
    label: Pixel-injection recovery by injected flux (S/N>=6) from 08_injections.py
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/hiermodel_summary.csv
    label: Hierarchical geometry model per detector - LOO MADs for trace offset and wavelength zero point, usable flags
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/inventory_wfss.tsv
    label: WFSS inventory from data/index/keys.tsv - grism/prism Level-2 counts by program (no Level-3/4 dispersed products)
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/control_eval.csv
    label: Control-sample evaluation - DESI predicted-line S/N, blank maxima, anti-line minima
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/latent_check.txt
    label: Latent-image (persistence) test for all 18 candidates - 582 predecessor pairs, 0 saturated or AB<18 within 6px hits
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/novelty_skydex.txt
    label: Skydex index topic check (no systematic grism emission-line census in published entries)
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/RULES.md
    label: Frozen selection rules written 2026-12-12 after control evaluation and before candidate unblinding
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/minor_tables.txt
    label: Minor tables concatenated - pixel-check cross offsets, passer SIMBAD/Skydex cones, control clean-check table
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/00_inventory.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/01_simbad_controls.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/02_setup.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/03_sources_generic.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/03c_sources_1089.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/04_select_pfac.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/04b_filter_cov.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/05_eval_controls.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/06_search.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/07_plot.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/08_injections.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/09_figs.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/10_latent.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/12_classify.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/12b_secondary.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/15_vet.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/16_pixel_check.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/17_novelty.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/18_final_table.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/19_draft.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/30_stage.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/31_bundle.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/40_coverage.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/44_geom.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/46b_hiermodel.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/47b_extract.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/49_stack.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/speclib.py
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/gate_run.sh
    label: Pipeline step
  - path: findings/code/roman-commissioning-grism-emission-line-candidates/run_all.sh
    label: Pipeline step
  repo: null
  data_inputs: Roman WFI Level-2 grism/prism cal.asdf and Level-4 catalogues of programs 1088, 1084, 1089 (STScI public bucket, stpubdata/roman/public); PFAC master catalogue from program 1084 (project work/highz, read-only copy); DESI DR1 field redshifts in PFAC (project table)
credit:
  observed_by: 'Nancy Grace Roman Space Telescope Wide Field Instrument, commissioning program 1088 CAR-919 Dithered Grism Opportunity CAR (PI James Rhoads) and 1084 CAR-917 PFAC Deep Field (PI Thomas Barclay), processed and served by the Roman Science Operations Center at STScI (MAST)'
  measured_by: '@pmcao, Anna Cao and Alex Cao, with the analysis carried out by Claude (AI agents) on the public products'
  found_by: '@pmcao, Anna Cao and Alex Cao, with Claude (AI agents)'
data:
  survey: Roman Space Telescope WFI commissioning data, programs 1088 and 1084
  release: First public Roman commissioning release; bucket listing of 2026-12-12
  usage_rules: Public, non-proprietary data. Spectra and cutouts derived from the public Level-2 grism frames.
known_check:
  date: '2026-12-12'
  sources:
  - 'SIMBAD (Harvard mirror TAP), 2026-12-12: 10 arcsec cones at the 23 passers; control query for NGC 6543 returned the Cat''s Eye PN at 269.639, +66.633; one match (Gaia DR3 1652344631113670656, AGN, at pfac_003398, excluded as known); no other matches'
  - 'Skydex position index (commit aa97817, built 2026-12-12T09:35Z), 10 arcsec cones at the 23 passers: one match, pfac_036296 at 3.4 arcsec from a position in the roman-pfac-t-dwarf-candidates table (excluded; also a pixel-edge reject); programme query for 1088 listed the PFAC transient/dropout/T-dwarf entries, none a grism emission-line census. The offline validator (exit 0) flags internal-dedup proximity of the lead coordinates to roman-wfi-hot-pixel-false-transients at 33 arcsec (its 60 arcsec cone); the lead is a catalogue galaxy with a 16-exposure stacked spectrum, not a hot pixel.'
  - 'DESI DR1 PFAC field list (project table field_redshifts_desi.csv, 155 zwarn=0 objects): no match within 5 arcsec of the 18 new candidates; 131 were used as continuum/wavelength controls'
  - 'NOT CHECKED: Euclid NISP grism emission-line galaxy catalogues for this field; VizieR cones (not queried); the Transient Name Server (not applicable to persistent grism sources; not queried). NED cones were not queried by the measurement agent; the coordinator''s live Skydex validator (2026-12-12) returned NED WISEA J173620.88+730715.8 (extragalactic) 0.7 arcsec from the lead candidate Roman J173621.0+730715.5 — a known WISEA counterpart to that galaxy, with no emission-line measurement in that record.'
  result: 18 of the 23 passers have no SIMBAD, DESI or Skydex match; Euclid grism catalogues were not checked, so novelty against them is not claimed.
reported_to: not yet
---

## Evidence
- **What was searched.** The public release holds dispersed data only as Level-2 images: 10,620 grism and 11,862 prism detector-exposures in 12 programs each, with no Level-3/4 dispersed product and no extracted spectrum (own count from data/index/keys.tsv, attached inventory). This search uses the PFAC field: program 1088 grism frames cached from the bucket (137 detector-exposures, all 2026-10-17), restricted to detectors WFI01, WFI02 and WFI03 (below). Of 39,154 PFAC master-catalogue sources with F158 18.0-22.5 and all four bands measured, 3,180 have >=8 cached grism frames and 1,673 have >=3 frames on usable detectors and were stacked.
- **Rules first.** The statistic and cuts (work/muse_grism/RULES.md in the project repository, attached) were written on 2026-12-12 after the control sample was evaluated and before any candidate-sample spectrum was extracted. One strong control peak (gal_023600, 20 sigma at 1772 nm) had been seen in controls and is disclosed in RULES.md; in the candidate sample it fails the frozen blank-maximum cut (its blank-offset maximum is 137 sigma from a neighbouring trace) and is not claimed.
- **Geometry and wavelength.** No dispersion model is in the release. Trace geometry per exposure was measured from catalogue stars in the frames themselves (44_geom.py, widened wavelength grid per work/highz/HANDOFF.md: t_ref -620..-260 px, k 0.95-1.15 nm/px) and modelled hierarchically (global surface in detector position plus a per-exposure offset, 46b_hiermodel.py). Leave-one-out MADs: wavelength zero point 2.6, 2.0, 3.9 px on WFI01/02/03 (about 2-4 nm), trace column 4.3, 7.6, 2.4 px. All other grism detectors fail: on WFI06/08/13/14/15/16/17 almost no star passes the clean cuts (cross-dispersion width about 3.3 px against 1.9-2.6 px on WFI01-03), and WFI10/11 exceed the MAD limits. Those detectors contribute no candidates; the searched area is the part of the PFAC field covered by WFI01-03 in the cached frames.
- **Extraction.** 47b_extract.py sums within ceil(2 sigma) of the predicted trace after per-row sideband (12-60 px) median subtraction, with 16 blank offsets for noise and a per-row brightest-contaminant magnitude (cmag) from catalogue traces. Stacks (49_stack.py) subtract a running median (+-40 rows) per exposure, combine by inverse-variance mean with 4-sigma clipping, and take sigma(lambda) from the MAD of stacked blanks within +-25 nm.
- **Controls.** (1) DESI galaxies: 131 matched to the master catalogue, 12 stacked; predicted [SIII], HeI, Pa-gamma, [FeII] and Pa-beta lines at the DESI redshifts reach at most 3.7 sigma - their expected NIR line fluxes (about 1e-17) are below the stacked sigma (median 3.41e-17), so they validate continuum and wavelength (extracted/catalogue fnu about 1.1 for clean examples) but do not demonstrate line recovery. (2) Pixel injections into candidate/target extracts (2,4,8,16e-17 erg/s/cm2 at six wavelengths, ~1,620 stacks per flux): recovered/injected medians 0.99, 0.98, 0.98, 0.98; fraction recovered at S/N>=6: 2.7%, 2.7%, 3.5%, 51%. (3) Control sample at the frozen cuts: 3 of 152 pass (gal_033351, gal_094014, vstar_033379; all three are the same sky objects as candidate-sample passers pfac_011820/011833 and one further control object). (4) Anti-line: 422 of 1,673 candidates and 39 of 152 controls have min S/N <= -6, showing the raw statistic has heavy tails from continuum breaks; the cmag, continuum-ratio, half-split and blank-maximum cuts are what reduce 577 objects with max S/N>=6 to 23.
- **Contamination lesson.** The largest peaks in the whole control sample (S/N 27-143) are bright neighbours: cmag 14.5-18 at the peak and extracted flux 15-270 times the catalogue flux. The frozen cmag>21 and continuum-ratio 0.6-1.7 cuts remove them; every claimed candidate has cmag>=21.1 (or no contaminant, cmag=99) and continuum ratio 0.62-1.50.
- **Pixel verification.** Median 2-D rectified cutouts for all 23 passers (16_pixel_check.py): the five strongest shown in the images; emission knots sit within 7 px cross-dispersion of the predicted trace for 21 passers. Two (pfac_004970 at -17 px, pfac_036296 at -20 px) peak at the cut edge and are rejected as neighbour traces. All passers are from the single grism date 2026-10-17 (10-21 exposures each, on up to three detectors across dithers).
- **Latent-image test (all 18 candidates).** For every candidate, the two preceding exposures on the same detector were examined at the direct pixel (10_latent.py, after code/transients2/21_latent_check.py; completed 2026-12-12 after coordinator review revealed the first run covered only the six strongest - this is completion of the required test in RULES S6, not a change to any cut): 582 predecessor pairs in total (20-56 per candidate), 0 show a saturated pixel within 3 px or a catalogue source brighter than AB 18 within 6 px. Brightest predecessor source within 6 px is AB 21.87 or fainter, or none, for every candidate; the brightest within 40 px is AB 14.72 for pfac_005605 (40 px away; no source within 6 px) and AB 14.88 for pfac_026233, likewise outside 6 px. Largest idle time before a detection exposure whose predecessor is in another visit is 55 s in all cases. All 18 pass; none was removed.

## Measured
Line flux is the continuum-subtracted line-sum at the peak wavelength (1 nm grid), in units of 1e-15 erg/s/cm2 in this table (attached table gives 1e-17 units). Wavelength accuracy is about 2-4 nm; line widths are broadened by the +-5-row box and zero-point jitter to roughly 10 nm.

| Name | RA, Dec (deg) | F158 | Line (nm) | Flux (1e-15) | S/N | sigma (1e-17) | r50 (arcsec) |
|---|---|---|---|---|---|---|---|
| Roman J173621.0+730715.5 | 264.087619, +73.120979 | 19.46 | 1213 | 2.37 | 103.8 | 2.3 | 0.13 |
| Roman J173642.5+730239.3 | 264.176909, +73.044260 | 21.29 | 1445 | 1.27 | 77.3 | 1.6 | 0.41 |
| Roman J173734.5+732412.0 | 264.393773, +73.403323 | 19.97 | 1586 | 2.35 | 64.0 | 3.7 | 0.13 |
| Roman J173735.1+732349.8 | 264.396201, +73.397169 | 21.85 | 1381 | 2.02 | 60.2 | 3.3 | 0.22 |
| Roman J173637.9+725952.5 | 264.157887, +72.997928 | 20.53 | 1239 | 1.53 | 48.6 | 3.2 | 0.13 |
| Roman J173616.0+730215.5 | 264.066818, +73.037648 | 22.09 | 1040 | 0.96 | 19.4 | 4.9 | 0.49 |
| Roman J173701.0+732132.5 | 264.254230, +73.359038 | 21.39 | 1353 | 0.48 | 18.9 | 2.5 | 0.40 |
| Roman J173726.5+732413.7 | 264.360327, +73.403800 | 18.67 | 1322 | 0.42 | 12.6 | 3.3 | 0.14 |
| Roman J173721.0+732345.9 | 264.337561, +73.396072 | 22.21 | 1673 | 0.33 | 12.1 | 2.7 | 0.23 |
| Roman J173625.2+732007.8 | 264.104895, +73.335513 | 18.57 | 1666 | 0.21 | 10.8 | 1.9 | 0.18 |
| Roman J173633.2+731242.2 | 264.138131, +73.211735 | 20.73 | 1077 | 0.60 | 10.3 | 5.8 | 0.77 |
| Roman J173654.9+730427.9 | 264.228804, +73.074420 | 22.34 | 1822 | 0.16 | 9.7 | 1.7 | 0.56 |
| Roman J173643.6+731846.2 | 264.181841, +73.312845 | 21.89 | 1268 | 0.23 | 9.4 | 2.4 | 0.35 |
| Roman J173721.3+731928.4 | 264.338555, +73.324550 | 19.65 | 1250 | 0.17 | 9.2 | 1.9 | 0.13 |
| Roman J173620.9+731915.0 | 264.087050, +73.320836 | 22.44 | 1424 | 0.13 | 7.3 | 1.7 | 0.28 |
| Roman J173728.5+732411.6 | 264.368870, +73.403214 | 18.03 | 1900 | 0.33 | 7.0 | 4.7 | 0.15 |
| Roman J173707.3+731957.5 | 264.280601, +73.332651 | 18.45 | 1222 | 0.13 | 7.0 | 1.8 | 0.15 |
| Roman J173540.4+730416.0 | 263.918150, +73.071122 | 21.53 | 1615 | 1.19 | 6.5 | 18.3 | 0.48 |

The attached passers table also lists cmag, continuum ratio, half-split S/N, frame count, cross-dispersion peak offset, SIMBAD matches and the verdict for all 23 frozen-cut passers, including the five excluded objects.

## Inferred
- **Line identifications are tentative.** For most objects the single strong line is consistent with H-alpha at z=0.6-1.8 (with [NII] blended within the peak) or, for a few, [OIII] 5007 at z=1.4-2.5; the [OIII]4959 companion separation matches for pfac_026233 (4959 at about 1368 nm, 23 sigma in the stack) and pfac_030258, and [OIII] is present at the H-alpha position for pfac_032769 (z=1.55 hypothesis: [OIII]5007 at 1276 nm, 9 sigma). No redshift is claimed as measured: no object has a second independent line at >=5 sigma with a wavelength ratio matching a known pair within tolerance, except the [OIII] doublet cases just named, whose H-alpha counterparts are absent or weak.
- **Class.** Point-like (r50 0.13-0.18 arcsec) strong-line objects such as pfac_004661, pfac_007237 and pfac_010943 are compact emission-line galaxies or AGN; extended ones (r50 0.35-0.77 arcsec, e.g. pfac_012527, pfac_018176) are galaxies. No object is classified as a planetary nebula, H II region, Wolf-Rayet or Be star: all are extragalactic-field sources at F158 18.0-22.4 with no Galactic emission-line catalogue match. The two control-sample passers (a compact galaxy and a variable-star-catalogue point source) show the sample can contain such contaminants at the few-object level.
- **Sensitivity.** Median stacked sigma is 3.41e-17 erg/s/cm2 per 1 nm grid point; the 6-sigma line-flux limit is therefore about 1.2-1.8e-16 erg/s/cm2 for a typical object, matching the injection recovery (51% at 1.6e-16). Fainter lines, and lines on the excluded detectors, are not searched.

## Confidence
That the 18 listed objects have a real spectral feature at the stated wavelength, centred on their traces in the median 2-D cutouts, is measured. That the feature is an unresolved emission line rather than a continuum break mis-subtracted is supported by the narrow peaks and flat baselines in the spectra but not proven for the weakest (S/N 6.5-7.5) objects. Redshift and class identifications are tentative by the criteria above. The single-date stacking is mitigated by 10-21 exposures per object across dithers and detectors, by the half-split requirement, and by the per-candidate latent test on all 18 (582 predecessor pairs, 0 hits); a second grism epoch does not exist in the release for this field.

## Left out
- Detectors WFI04-WFI18 in PFAC (geometry unusable, see Evidence), all frames not in the highz cache (the full 810-detector-exposure 1088 grism set was not downloaded), and the prism data (used only in the parent project's T-dwarf/dropout work, not searched here).
- 1,507 of the 3,180 selected sources (no >=3 frames on usable detectors) and everything fainter than F158 22.5 or brighter than 18.0.
- gal_023600 (20 sigma at 1772 nm in controls; fails the frozen blank-maximum cut in the candidate sample), pfac_004970 and pfac_036296 (pixel-edge neighbour traces), pfac_003398 (SIMBAD-known Gaia AGN).
- Program 1089 (NGC 1433 field) was attempted as a second field and stopped at geometry: its only imaging catalogue at the grism pointing is a single F158 exposure, per-exposure clean stars are 6 (against 13-20 in PFAC) with a single-band SED, giving about 18 tightened stars per detector over three exposures, below the frozen usable threshold of 40. No 1089 candidate search was run.
- Euclid grism emission-line catalogues, NED and VizieR were not checked (see known_check).

## Open questions
- A second grism epoch or prism spectrum (program 1084 prism covers this field; three prism detectors passed the geometry stage) would confirm the lines and redshifts; the present release's prism frames for PFAC were not stacked for these objects.
- Checking Euclid NISP grism emission-line catalogues in the PFAC/Euclid Deep Field South overlap would test novelty against that survey.
- Whether the point-like strong-line objects are AGN can be tested with their line widths and [NII]/H-alpha ratios once the blend is resolved by a higher-resolution spectrum.

## Reproduce
Code and tables are attached; run_all.sh lists the commands in order (gated drivers: driver_pfac*.sh steps are in run_all.sh). Inputs: Roman Level-2 grism frames and Level-4 catalogues (STScI public bucket); PFAC master catalogue and DESI field table from the project highz search (read-only copies).

## Corrections
None.
