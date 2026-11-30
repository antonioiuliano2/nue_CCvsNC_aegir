'''add info from GENIE GST File about the neutrino interaction'''

import ROOT as r

import sys
import os

aegir_infofile = sys.argv[1] if len(sys.argv) > 1 else "aegir_highlevel_variables.root"
genie_gstfile = sys.argv[2] if len(sys.argv) > 2 else "2026_11_16_4e18_NeutrinoDetector_allflavours.gst.root"

aegirinfo = r.TFile.Open(aegir_infofile)
aegir_ntuple = aegirinfo.Get("nu_aegir_info")

genieinfo = r.TFile.Open(genie_gstfile)
genie_ntuple = genieinfo.Get("gst")
genie_ntuple.BuildIndex("iev")
outfile = r.TFile("genie_gstinfo_variables.root", "recreate")
outntuple = r.TNtuple("nu_genie_info", "genie_gstinfo_variables.root",
                       "evID:orig_evID:nu_pdg:nu_E:nu_px:nu_py:nu_pz:is_cc:is_dis")

# start loop over aegir events, and for each event, find the corresponding GENIE event
for i in range(aegir_ntuple.GetEntries()):
    aegir_ntuple.GetEntry(i)
    aegir_evID = aegir_ntuple.evID
    orig_evID = aegir_ntuple.orig_evID
    
    genie_ntuple.GetEntryWithIndex(int(orig_evID))
    nu_pdg = genie_ntuple.neu
    nu_E = genie_ntuple.Ev
    nu_px = genie_ntuple.pxv
    nu_py = genie_ntuple.pyv
    nu_pz = genie_ntuple.pzv
    
    is_cc = int(genie_ntuple.cc)
    is_dis = int(genie_ntuple.dis)
    
    #fill information in the outputntuple
    outntuple.Fill(aegir_evID, orig_evID, nu_pdg, nu_E, nu_px, nu_py, nu_pz, is_cc, is_dis)

#write outputfile
outfile.cd()
outntuple.Write()
outfile.Close()
    
    