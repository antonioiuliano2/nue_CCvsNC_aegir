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
Launch with

```
pixi run phlex -c workflows/genie_reader_st_geomodel_field.jsonnet --stage simulation
```

## aegir genie_reader output info
The RNTuple have the following branches-fields:
* **EventHeader**, providing useful event information, including original event id (see later)
* **MCParticles**, which are the input particles passed from GENIE gRooTracker file.
 **Note**: by default the initial neutrino is NOT included, only final states.
* **SimParticles**, info about all particles generated in the simulation (not only the MC primary ones).
* **SimHits**, info about true Monte Carlo hits stored in the detector sensitive volumes.
For FairShip users: SimHits is basically all detector MCPoints into one. 

DetectorID identifies the main subdetector, NOT the subdetector plane/layer (you need to derive it yourself from hit coordinates)
                    
MCTrack is split in MCParticle and SimParticle.

# match aegir simulation with GENIE information
Due to multi-threading nature of aegir, it does NOT read GENIE input file sequentially (for example event 27 is read before event 6).

To match the original input file and add GENIE information (neutrino 4momenta, isCC, isDIS..), the event header original_event_id is provided. This matches the EvtNum Branch in gRooTracker input GENIE file (iev in GST format).

So you need to use this branch to match the events (`BuildIndex("EvtNum")`, `GetEntryWithIndex(original_event_id)`)



# sea-cucumber
Standard views **snd1.toml** to draw only the SND, small change to the branch to see neutrino vertex (according to mother id)
