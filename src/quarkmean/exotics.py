"""Published hidden-charm pentaquark masses and the hadron pairs they sit next to. Units: MeV."""

from dataclasses import dataclass

from .averages import Measurement

LHCB19 = "LHCb, PRL 122 (2019) 222001"
LHCB20 = "LHCb, Sci. Bull. 66 (2021) 1278"
LHCB22 = "LHCb, PRL 131 (2023) 031901"
BELLE25 = "Belle/Belle II, PRL 135 (2025) 041901"

# PDG 2025 summary tables
HADRONS = {
    "Sigma_c+": (2452.65, 0.19),
    "Xi_c+": (2467.71, 0.23),
    "Xi_c0": (2470.44, 0.28),
    "D0": (1864.84, 0.05),
    "D-": (1869.66, 0.05),
    "D*0": (2006.85, 0.05),
    "D*-": (2010.26, 0.05),
}


@dataclass(frozen=True)
class Pentaquark:
    name: str
    quarks: str
    baryon: str
    meson: str
    measurements: tuple[Measurement, ...]

    @property
    def threshold(self) -> float:
        """Mass of the free baryon plus the free (anti)meson."""
        return HADRONS[self.baryon][0] + HADRONS[self.meson][0]


def _m(label, v, su, sd, yu, yd, src):
    return Measurement(label, v, su, sd, yu, yd, src)


PENTAQUARKS = (
    Pentaquark(
        "Pc(4312)+", "c cbar u u d", "Sigma_c+", "D0",
        (_m("LHCb 2019", 4311.9, 0.7, 0.7, 6.8, 0.6, LHCB19),),
    ),
    Pentaquark(
        "Pc(4440)+", "c cbar u u d", "Sigma_c+", "D*0",
        (_m("LHCb 2019", 4440.3, 1.3, 1.3, 4.1, 4.7, LHCB19),),
    ),
    Pentaquark(
        "Pc(4457)+", "c cbar u u d", "Sigma_c+", "D*0",
        (_m("LHCb 2019", 4457.3, 0.6, 0.6, 4.1, 1.7, LHCB19),),
    ),
    Pentaquark(
        "Pcs(4338)0", "c cbar u d s", "Xi_c+", "D-",
        (_m("LHCb 2022", 4338.2, 0.7, 0.7, 0.4, 0.4, LHCB22),),
    ),
    Pentaquark(
        "Pcs(4459)0", "c cbar u d s", "Xi_c0", "D*0",
        (
            _m("LHCb 2020", 4458.8, 2.9, 2.9, 4.7, 1.1, LHCB20),
            _m("Belle 2025", 4471.7, 4.8, 4.8, 0.6, 0.6, BELLE25),
        ),
    ),
)  # fmt: skip

# A claim that did not survive. Masses in MeV.
# NA49 at CERN, hep-ex/0310014: Xi- pi- peak, quarks d s d s ubar. Xi- count from the PDG listing.
# E690 at Fermilab, hep-ex/0507056 = PRL 95 (2005) 152001: 95% limits as a share of Xi(1530).
CLAIM_1862 = {"mass": 1862, "error": 2, "significance": 4.0, "xi_minus": 1640}
SEARCH_E690 = {
    "xi_minus": 513_000,
    "xi1530": 93_728,
    "limit_events": 310,
    "limits_percent": {"Xi- pi-": 0.3, "Xi- pi+": 1.1, "anti-Xi+ pi-": 1.3, "anti-Xi+ pi+": 1.3},
}
