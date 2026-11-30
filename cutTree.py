import ROOT as r

#inputfile = r.TFile.Open("2026_11_16_4e18_NeutrinoDetector_allflavours.rootracker.root")
#inputtree = inputfile.Get("gRooTracker")

#outputfile = r.TFile("CutSiTarget_2026_11_16_4e18_NeutrinoDetector_allflavours.rootracker.root","RECREATE")
#outputtree = inputtree.CopyTree("EvtVtx[2]<27.90")

inputfile = r.TFile.Open("2026_11_16_4e18_NeutrinoDetector_allflavours.gst.root")
inputtree = inputfile.Get("gst")

outputfile = r.TFile("CutSiTarget_2026_11_16_4e18_NeutrinoDetector_allflavours.gst.root","RECREATE")
outputtree = inputtree.CopyTree("vtxz<27.90")

outputtree.Write()
outputfile.Close()