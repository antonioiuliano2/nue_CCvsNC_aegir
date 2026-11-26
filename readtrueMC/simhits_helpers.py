'''list of general helper function to access sim_hits information from aegir files
reference: https://github.com/ShipSoft/data-model/blob/main/include/SHiP/SimHit.hpp
 Simulation hit from Geant4 sensitive detectors
 struct SimHit {
  std::int32_t detector_id{0};
  std::int32_t geometry_node_id{0};
  std::int32_t track_id{0};
  std::int32_t pdg_code{0};
  std::array<double, 3> position{0, 0, 0};  ///< Hit position [mm]
  std::array<double, 3> momentum{0, 0, 0};  ///< Momentum at hit [GeV/c]
  double energy_deposit{0};                 ///< Energy deposited [GeV]
  double time{0};                           ///< Global time [ns]
  double path_length{0};                    ///< Step length [mm]

  bool operator==(SimHit const&) const = default;
};
'''
from particle import PDGID, Particle

def momentum(hit):
    """|p| of a three-vector given as a sequence (px, py, pz)."""
    return (hit.momentum[0] * hit.momentum[0] + hit.momentum[1] * hit.momentum[1] + hit.momentum[2] * hit.momentum[2]) ** 0.5


def transverse(hit):
    """Transverse component sqrt(px^2 + py^2)."""
    return (hit.momentum[0] * hit.momentum[0] + hit.momentum[1] * hit.momentum[1]) ** 0.5

def charge(hit):
    """Charge of a hit"""
    pid = PDGID(hit.pdg_code)
    if pid.is_valid:
        return pid.charge
    else:
        print(f"charge: unknown pdg {hit.pdg_code}")
        return -9999

def mass(hit):
    """Mass of a hit"""
    pid = PDGID(hit.pdg_code)
    if pid.is_valid:
        if pid.is_nucleus():
            return pid.A
        else:
            return Particle.from_pdgid(hit.pdg_code).mass
    else:
        print(f"mass: unknown pdg {hit.pdg_code}")
        return -9999

def total_energy(hit):
    """Energy of a hit"""
    return (momentum(hit)**2 + mass(hit)**2)**0.5