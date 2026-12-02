import ROOT as r
>|VTE(7600)import sys

inputfile = r.TFile.Open(sys.argv[1])
outputfile = r.TFile("CutSiTarget_"+sys.argv[1],"RECREATE")
if "gst" in inputfile.GetListOfKeys():
 inputtree = inputfile.Get("gst")
 outputtree = inputtree.CopyTree("vtxz<24.52")
 outputtree.Write()
 outputfile.Close()
elif "gRooTracker" in inputfile.GetListOfKeys():
 inputtree = inputfile.Get("gRooTracker")
 outputtree = inputtree.CopyTree("EvtVtx[2]<24.52")
 outputtree.Write()
 outputfile.Close()
