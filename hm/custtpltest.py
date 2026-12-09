import sys
import re
import os
import os.path
import json
import shutil
import subprocess
from modeller import *
from modeller.automodel import *

argc = len(sys.argv)

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.chdir("..")
sys.path.append(os.getcwd())
os.chdir("data")

import data.globals
import data.protutils
import data.odorutils
import data.dyncenter

data.protutils.load_prots()
data.odorutils.load_odors()

os.chdir(os.path.dirname(os.path.abspath(__file__)))

aln = """
----------------------------------------------------------MDGGNQSEGSEFLLLGMSESPEQQRILFWMFLSMYLVTVVGNVLIILAISS---------------------
---------------------------------------------------------------------------------DSRLHTPVYFFLANLSFTDLFFVTNTIPKMLVNL---------------
---------------------------------------------------------------QSHNKAISYAGCLTQLYFLVSLVALDNLILAVMAYDRYVAICC------------------------
-------------------------------------------------------------------------------PLHYTTAMSPKLCILLLSLCWVLSVLYGLIHTLLMT---------------
------------------------------------------------------RVTFCGSRKIHYIFCEMYVLLRMACSNIQINHTVLIATGCFIFLIPFGFVIISYVLIIRAILRI------------
--------------------------------------------------------------------------PSVSKKYKAFSTCASHLGAVSLFYGTLCMVYLKPLH--------------------
------------------------------------------------------------------------------TYSVKDSVATVMYAVVTPMMNPFIYSLR------------------------
------------------------------------------------------------------------------------------------NKDMHGALGRLLDKHFKRLT--------------
---------------------------------------------------------------------------------------------------*
"""

data.protutils.custom_pdb_template(aln, "OR1D2", "tpl/testing.pdb")

