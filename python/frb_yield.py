# see also : /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/logbook//20220416_FRB_limits_summary.odt
#
from optparse import OptionParser

# plotting :
from pylab import *
import numpy
import math
import matplotlib.pyplot as plt
import matplotlib.dates as md  # to convert unix time to date on X-axis
import matplotlib.patches as patches
# from matplotlib.ticker import LogLocator
from matplotlib.ticker import FormatStrFormatter
from matplotlib.ticker import (MultipleLocator, AutoMinorLocator)

import os
import sys
import copy
import time
import math
from scipy.interpolate import interp1d # for interpolation
from scipy import stats


import matplotlib
matplotlib.rc('xtick', labelsize=25)
matplotlib.rc('ytick', labelsize=25)

# import radec2azim

# time operations :
from astropy.coordinates import SkyCoord, EarthLocation
from astropy.time import Time
from datetime import datetime
MWA_POS=EarthLocation.from_geodetic(lon="116:40:14.93",lat="-26:42:11.95",height=377.8)


def parse_options(idx):
   global debug_level

   usage="Usage: %prog [options]\n"
   usage += "Plotting FRB rates using results of different papers scaled down to 150 or 200 MHz :\n"

   parser = OptionParser(usage=usage,version=1.00)

   # General parameters :
   parser.add_option('-s','--ref_survey','--rate_survey',dest="reference_rate_survey",default="chime", help="Survey that measured the FRB rate [default %default]")

   # TEST : azim=0, za=0, lst=15.4
   parser.add_option('-g','--grid','--show_grid',action="store_true",dest="show_grid",default=False, help="Show grid lines [default %default]")
#   parser.add_option('--legend_with_curves','--include_curves',action="store_true",dest="legend_with_curves",default=False, help="Include curves in the legend [default %default]")
#   parser.add_option('-F','--fluence_threshold','--fluence_threshold','--fluence_cutoff',dest="fluence_threshold",default=200.00, help="Fluence threshold in Jy ms [default %default Jy ms]",type="float")
   parser.add_option('--description','--add_plot_text','--text',action="store_true",dest="add_plot_text",default=False, help="Add text to plot [default %default]")
   parser.add_option('--plot_fit',action="store_true",dest="plot_fit",default=False, help="Plot fitted curve [default %default]")
   (options, args) = parser.parse_args(sys.argv[idx:])

   print("#####################################################################################################")
   print("PARAMETERS:")
   print("#####################################################################################################")
   print("#####################################################################################################")

   return (options, args)


#####################################################################################################

#####################################################################################################
def frb_rate_euclidean( fluence, fluence_ref, frb_rate_ref , debug=True ) :
   if debug :
      print("DEBUG : frb_rate_euclidean(%.4f,%.4f,%.4f)" % (fluence, fluence_ref, frb_rate_ref))
#   frb_rate = frb_rate_ref*math.pow( fluence/fluence_ref , -1.5 )
#   frb_rate = 1
   frb_rate = float(frb_rate_ref)*math.pow( (float(fluence)/float(fluence_ref)) , -1.5 )

   if debug :
      print("DEBUG :    %.8f " % (frb_rate))

   return frb_rate

#####################################################################################################
# Given certain FRB rate at, for example, 700 FRBs / day / sky above fluence 700 Jy ms , it returns
# FRB rates for various fluences in the range min_fluence to max_fluence
#####################################################################################################
def calc_frb_rates_vs_fluence( freq_target,                    # target frequency
                               fluence_ref, frb_rate_ref ,     # reference fluence and FRB rate
                               freq_ref=154, spectral_index=0, # reference frequency and spectral index for scaling, 0 - flat spectrum
                               min_fluence=1, max_fluence=10000,
                               fluence_step=1, # range to be outputted
                               options=None, tag=""
                             ):
   out_fluence = []
   out_rates   = []
   out_rate    = -1

   fluence_freq = fluence_ref*math.pow( (float(freq_target)/float(freq_ref)) , spectral_index )

   fluence = min_fluence
   while fluence < max_fluence :
      frb_rate = frb_rate_euclidean( fluence, fluence_freq, frb_rate_ref )

      out_fluence.append( fluence )
      out_rates.append( frb_rate )

      if math.fabs(fluence - options.fluence_threshold) < 0.00001 :
         out_rate = frb_rate

      fluence += fluence_step

#      if fluence > 10 :
#         fluence_step = 10

#      if fluence > 100 :
#         fluence_step = 100

#      if fluence > 1000 :
#         fluence_step = 1000

   if out_rate > 0 :
      print("FRB rate for these data and fluence threshold = %.4f Jy ms is %.4f FRBs/day/sky (%s)" % (options.fluence_threshold,out_rate,tag))
   else :
      print("WARNING : could not determine FRB rate for the fluence threshold = %.4f Jy ms (%s)" % (options.fluence_threshold,tag))

   return (out_fluence,out_rates,out_rate)

# https://matplotlib.org/3.5.0/api/_as_gen/matplotlib.pyplot.legend.html
# legend()
# legend(handles, labels)
# legend(handles=handles)
# legend(labels)
def do_plots(options) :
   fig_size_x=20
   fig_size_y=10
   legend_list = []
   plot_list   = []
   legend_location = "upper right"

   plt.figure( figsize=( fig_size_x , fig_size_y ) )
   fig = plt.gcf()
   plt.xlim(( 0.8, 10000 ))
   axes = plt.gca()
   axes.set_yscale('log')
   plt.yticks( [0.01,0.1,10] )

def get_frb_rate_measurement(survey_name="chime") :
   ##################################################################################################################################################################
   #                             Shannon et al. 2018 page 5 in /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/FRB_rates/ASKAP/Shannon_et_al_2018.pdf
   #
   # 37 +/- 8 /day/sky
   # above threshold = 26 Jy ms (w/1.26 ms)^{-1/2}
   # Frequency spectral index scaling_index=-2.1
   fluence_limit_rshannon = 26
   frb_rate_rshannon = 37
   spectral_index_rshannon = -2.1
   freq_shannon = 1400.00

   if survey_name == "askap" or survey_name == "shannon" :
      return (37, 26, -2.1, 1400.00)

   ##################################################################################################################################################################
   #                                     Parent et al (2020) /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/FRB_rates/GBT/ acroread Parent_et_al_2022.pdf
   # Rate = 3400+15400-3300 above fluence 1.44 Jy ms
   #
   # How to convert flux limit to fluence limit ? Is it assuming Gaussian of peak = Peak flux ?
   # Parent FRB peak flux = 0.368 Jy, fluence = 1.26 Jy ms -> ratio = (1.26/0.368) = 3.423913043 [ms]
   # Limiting flux density for the rate = 0.42 Jy -> Fluence = (1.26/0.368)*0.42 Jy ms = 1.44 Jy ms (as above!)
   #
   ##################################################################################################################################################################
   fluence_limit_parent_gbt = 1.44
   frb_rate_parent_gbt = 3400
   spectral_index_parent_gbt  = 0. # 350 MHz is very close to we can assume pessimistic (specrtal index = 0) scenario
   freq_parent_gbt = 350.00

   if survey_name == "gbt" or survey_name == "parent" :
      return (3400, 1.44, 0.0, 350.00)

   ##################################################################################################################################################################
   # CHIME :   /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/FRB_rates/CHIME
   #             https://ui.adsabs.harvard.edu/abs/2021ApJ...923....1P/abstract
   #
   #          In this assumption, the derived FRB rate was RFRB = 820 /sky/day above a fluence F > 5 Jy ms. in /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/FRB_Newsletter_202203/2203.04890.pdf
   #              https://ui.adsabs.harvard.edu/abs/2021ApJS..257...59C/abstract
   # " We infer a sky rate of [820 +/- 60(stat.) +220 -200(sys.)]/sky/day above a fluence of 5 Jy ms at 600 MHz, with a scattering time at 600 MHz under 10 ms and DM above 100 pc cm-3. "
   #
   ##################################################################################################################################################################
   ##################################################################################################################################################################
   fluence_limit_chime = 5
   frb_rate_chime = 820
   freq_chime = 600.00

   if survey_name == "chime" or survey_name == "cat2" :
      return (820, 5.0, 0.0, 600.00)


   ##################################################################################################################################################################
   # LOFAR :   /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/FRB_rates/LOFAR/2012.08348_MS.pdf
   #           pm = Pastor-Marazuela, Ines : https://ui.adsabs.harvard.edu/abs/2021Natur.596..505P/abstract
   #           FRB rate based on FRB20180916B burst rate at 150 megahertz, we find there are 3-450 FRBs in the sky per day above 50 Jy ms.
   #           By extending this limit with Euclidean fluence scaling, the rate becomes RFRB = 90  1400 sky1 day1.
   ##################################################################################################################################################################
   fluence_limit_lofar_pm_low = 50
   frb_rate_lofar_pm_low = 3
   fluence_limit_lofar_pm_high = 50
   frb_rate_lofar_pm_high = 450
   frb_rate_lofar_pm = (frb_rate_lofar_pm_low + frb_rate_lofar_pm_high) / 2.00
   fluence_limit_lofar_pm = (fluence_limit_lofar_pm_low+fluence_limit_lofar_pm_high)/2.00

   if survey_name == "lofar" or survey_name == "pm" :
      return (frb_rate_lofar_pm, fluence_limit_lofar_pm_low, 0.0, 150.00)


   ##################################################################################################################################################################
   # UTMOST : /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/FRB_Newsletter_202203/2203.04890.pdf
   #          /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB_rates/UTMOST
   #  1/ RFRB < 1000/sky/day at 843 MHz above a fluence F > 23 Jy ms
   #  2/ RFRB = 78 /sky/day above a fluence F > 11 Jy ms at 800 MHz ( Caleb et al, 2017 https://ui.adsabs.harvard.edu/abs/2017MNRAS.468.3746C/abstract )
   #  3/ RFRB = 98 /sky/day above a fluence F > 8 Jy ms at 800 MHz  ( Farah et al, 2019 https://ui.adsabs.harvard.edu/abs/2019MNRAS.488.2989F/abstract )
   ##################################################################################################################################################################
   fluence_limit_utmost = 8
   frb_rate_utmost = 98
   freq_utmost = 843.00

   if survey_name == "utmost" :
      return (98, 8.0, 0.0, 843.00)


   ##################################################################################################################################################################
   # PARKES : see /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/logbook//20220416_FRB_limits_summary.odt
   #   /home/msok/Desktop/GRANTS/2021/LIEF/SECTIONS/references/FRB/Parkes/
   #   Shivani Bhendari : https://ui.adsabs.harvard.edu/abs/2018MNRAS.475.1427B/abstract
   #   Not good : https://ui.adsabs.harvard.edu/abs/2019MNRAS.488.2989F/abstract
   ##################################################################################################################################################################
   fluence_limit_parkes = 2
   frb_rate_parkes = 1.7*1000
   freq_parkes = 1350.00 # 1200 - 1500 MHz

   if survey_name == "parkes" or survey_name == "shivani" :
      return (1700, 2.0, 0.0, 1350.00)

   ##################################################################################################################################################################
   #  BLINK RATE 2026
   ##################################################################################################################################################################
   # The 95% confidence interval is 1-333 sky−1 day−1 .
   fluence_limit_blink = 57.3
   frb_rate_blink = 59.76 # was 53.8
   freq_blink = 154.88

   if survey_name == "blink" or survey_name == "our" :
      return (59.76, 57.3, 0.0, 154.88)


   print(f"WARNING: unknown survey name {survey_name} -> returning default rate from CHIME")
   return (820, 5.0, 0.0, 600.00)

def frb_detections(fov_deg2, obstime_d, sens_jyms, reference_rate_survey="chime") :
   obstime_h = obstime_d * 24.00

   (ref_frb_rate, ref_fluence, ref_spectral_index, ref_frequency) = get_frb_rate_measurement(reference_rate_survey)
   print(f"INFO: using FRB rate measured by {reference_rate_survey}: {ref_frb_rate} FRBs/day/sky for fluence >= {ref_fluence} [Jy ms]")

   # def frb_rate_euclidean( fluence, fluence_ref, frb_rate_ref , debug=True ) :
   frb_rate = frb_rate_euclidean( sens_jyms, ref_fluence, ref_frb_rate )
   print(f"INFO: expected frb_rate = {frb_rate} at sensitivity {sens_jyms} [Jy ms]")

   allsky_deg2 = 41252.96 # deg^2 for 4PI steradians (4PI * (180/pi)^2)
   day_in_hours = 24.00

   n_frbs = frb_rate * (fov_deg2 / allsky_deg2) * (obstime_h / day_in_hours)
   print(f"FINAL: expected number of detections ~= {n_frbs}")

   return n_frbs


if __name__ == "__main__":
   (options, args) = parse_options(1)

   # Table from the SALF 2024 talk:
   # /home/msok/Desktop/Conferences/2024/SALF/TALK/MarcinSokolowski_SALF_2024.pptx
   # Survey | FoV [deg2] | Observing Time (T) in [days] | Sensitivity (S) in  [Jy ms] | Figure of merit  (M) NFRB / year
   
   # Parent et al. (2020) - reference survey with GBT, detected one FRB at 350 MHz | FoV0 = 0.27 | T0 = 45.5 | S0 = 1.26 | M0 = 2.1
   # /home/msok//Desktop/GRANTS/2020/LIEF/SECTIONS/references/GBT/Parent_2020_ApJ_904_92.pdf

   # Coenen et al. (2014) | 75 | 9.7 | 71 | 1.09
   # Karastergiou et al. (2015) | 24 | 60.25 | 310 | 1.6
   # Rajwade et al. (2020) | 0.61 | 58 | 46 | 0.62
   # Rowlinson et al. (2016) | 452 | 3.3 | 223 500 | 2.4 x 10-7
   # Tingay et al. (2015) | 610 | 0.44 | 700 | 3.6
   # Kemp et al. (2024) | 1600 | 3.65 | 840 | 31.1
   # An all-sky FRB detector | 12000 | At least ~180 per year  | 200 | 142

   # frb_detections(fov_deg2, obstime_h, sens_jyms, reference_rate_survey="chime") :
   n_frbs_parent = frb_detections(0.27, 45.5, 1.44, options.reference_rate_survey ) # T = 45.5 days on-sky (Parent et al. 2020, Sect. 4)

   print("Expected number of FRBs for surveys:")
   print(f"Parent et al. : {n_frbs_parent}")


#    do_plots(options)
