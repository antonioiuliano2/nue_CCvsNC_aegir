# Project on nue_CCvs_NC identification with SND

## Task
Identify electron neutrino charged current interaction vs all neutral current:
* efficiency?
* number of background events / signal events?
Estimate our sensitivity to the cross section vs energy

# Geometry

Follows the SD geometry branch (currently steel support mgc)
To do a second simulation with initial configuration only:
    * reduce HGC and MGC
    * keep MTC as it is, just disable planes during readout/analysis
Do NOT Change z of MTC envelopes, z placement must be kept as it and move HGC/MGC accordingly.

# GENIE simulation
Use gsimple input file:

Use gevgen_fnal simulation, then convert GHEP into gRooTracker with gntpc converter

# aegir
Use genie_reader plugin, workflow developed with the following main points:
    * Magnetic field enabled with the field map placements()
    * SND detectors sensitives with one plane sensible (true MC study, only enable Si_X layer to avoid duplication);
    * Energy cut to 100 MeV for particle info storage, 1 MeV for track follow-up not killed

# sea-cucumber
Standard views snd1.toml to draw only the SND, small change to the branch to see neutrino vertex (according to mother id)
