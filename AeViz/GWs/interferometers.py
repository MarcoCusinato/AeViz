import io
import os
import zipfile

import httpx
import numpy as np

from AeViz.units import aerray, aeseries, u
from AeViz.units.constants import constants as c
from AeViz.utils.files.path_utils import local_storage_folder, pltf
from AeViz.utils.files.string_utils import merge_strings

interferometers_list = [
    "ligo",
    "ligo_o5a",
    "ligo_o5b",
    "ligo_o4",
    "virgo",
    "virgo_o5a",
    "virgo_o5a_low",
    "virgo_o5b_low",
    "virgo_o4",
    "kagra",
    "kagra_o5",
    "kagra_o4",
    "ce",
    "ce_20km",
    "et",
    "et_10km",
    "decigo",
    "bdecigo",
    "lisa",
]


def decigo_asd():
    ## Computes the instrumental noise for decigo
    freq = np.logspace(-2, 2, 3000)
    scal_freq = 7.36

    def shot_noise(f):
        return 6.53e-48 * (1 + (f / scal_freq) ** 2)

    def prad_noise(f):
        return 4.8e-51 * f**-4 * (1 + (f / scal_freq) ** 2) ** -1

    def acc_noise(f):
        return 5.33e-52 * f**-4

    psd = shot_noise(freq) + prad_noise(freq) + acc_noise(freq)

    asd = np.sqrt(psd)
    return np.column_stack((freq, asd))


def bdecigo_asd():
    ## Computes the instrumental noise for b-decigo
    freq = np.logspace(-2, 2, 3000)
    S0 = 4.040e-46

    psd = S0 * (1.0 * 1.584e-2 / freq**4 + 1.584e-3 * freq**2)

    asd = np.sqrt(psd)
    return np.column_stack((freq, asd))


def lisa_asd():
    arm_lenght = 2.5e9
    freq = np.logspace(-5, 0, 3000)
    Sacc = 3e-15
    Soms = 15e-12
    acc_noise = (
        Sacc**2 * (1.0 + (0.4e-3 / freq) ** 2) * (1.0 + (freq / 8e-3) ** 4)
    )
    acc_noise *= (2.0 * np.pi * freq) ** (-4.0)
    acc_noise *= (2.0 * np.pi * freq / c.c.to(u.m / u.s).value) ** 2

    oms_noise = Soms**2 * (1.0 + (2.0e-3 / freq) ** 4)
    oms_noise *= (2.0 * np.pi * freq / c.c.to(u.m / u.s).value) ** 2
    angle = 2 * np.pi * freq * arm_lenght / c.c.to(u.m / u.s).value
    asd = np.sqrt(
        16
        * (np.sin(angle)) ** 2
        * (oms_noise + acc_noise * (3 + np.cos(angle)))
    )
    return np.column_stack((freq, asd))


class interferometer:
    def __init__(
        self,
        name: str,
        doi: str,
        url: str,
        location: tuple[float],
        arms_lenght: aerray,
        **kwargs,
    ):
        self.name = name
        self.doi = doi
        self.url = url
        self.latitude, self.longitude = location
        self.__utils_path = os.path.join(
            local_storage_folder(pltf()), ".utils", "psd"
        )
        self.__kwargs = kwargs
        self.__kwargs.setdefault("isPSD", False)
        self.__kwargs.setdefault("fcolumn", 0)
        self.__kwargs.setdefault("asdcolumn", 1)
        self.__kwargs.setdefault("skiprows", 0)
        self.__kwargs.setdefault("norm_by_lenght", False)
        self.arms_lenght = arms_lenght.to(u.m)

    def __download(self):
        with httpx.Client(http2=True, timeout=60, follow_redirects=True) as c:
            r = c.get(self.url)
            r.raise_for_status()
            content = r.content
        if zipfile.is_zipfile(io.BytesIO(content)):
            with zipfile.ZipFile(io.BytesIO(content)) as z:
                if "file" not in self.__kwargs:
                    raise ValueError(
                        "Specify a file to extract from the zip archive."
                    )
                names = [n for n in z.namelist() if not n.endswith("/")]
                fname = [nm for nm in names if self.__kwargs["file"] in nm]
                if len(fname) > 1:
                    raise ValueError("Too many files with the same name")
                fname = fname[0]
                return io.BytesIO(z.read(fname))

        return io.BytesIO(content)

    def __create_psd(self):
        if not os.path.exists(self.__utils_path):
            os.makedirs(self.__utils_path)
        if isinstance(self.url, str):
            arr = np.loadtxt(
                self.__download(),
                comments=("#", "%"),
                skiprows=self.__kwargs["skiprows"],
            )
        else:
            arr = self.url()
        freq = arr[:, self.__kwargs["fcolumn"]]
        asd = arr[:, self.__kwargs["asdcolumn"]]
        if self.__kwargs["isPSD"]:
            asd = np.sqrt(asd)
        if self.__kwargs["norm_by_lenght"]:
            asd /= self.arms_lenght.value
        np.savetxt(
            os.path.join(self.__utils_path, f"{self.name.lower()}.txt"),
            np.column_stack([freq, asd]),
            header="Frequency [Hz]\tPSD [1/Hz^{1/2}]",
        )

    def asd(self):
        psd_path = os.path.join(self.__utils_path, f"{self.name.lower()}.txt")
        if not os.path.exists(psd_path):
            self.__create_psd()
        asd = np.loadtxt(psd_path)
        frequency = aerray(
            asd[:, 0],
            u.Hz,
            "frequency",
            r"$f$",
            None,
            [asd[:, 0].min(), asd[:, 0].max()],
            True,
        )
        asd = aerray(
            asd[:, 1],
            u.Hz ** (-0.5),
            f"ASD_{self.name}",
            merge_strings(r"$\mathrm{ASD}_{\rm $", f"${self.name}$", "$}$"),
            None,
            [asd[:, 1].min(), asd[:, 1].max()],
            True,
        )
        return aeseries(asd, frequency=frequency)


ligo = interferometer(
    name="LIGO",
    doi="10.1088/0264-9381/32/7/074001",
    url="https://dcc.ligo.org/public/0203/T2500310/002/O5StrainCurves_freqabc.txt",
    location=((46.454801, 30.562894), (-119.407396, -90.774242)),
    arms_lenght=(4 * u.km),
    skiprows=1,
    asdcolumn=3,
)

ligo_o5a = interferometer(
    name="LIGO_O5a",
    doi="10.1088/0264-9381/32/7/074001",
    url="https://dcc.ligo.org/public/0203/T2500310/002/O5StrainCurves_freqabc.txt",
    location=((46.454801, 30.562894), (-119.407396, -90.774242)),
    arms_lenght=(4 * u.km),
    skiprows=1,
    asdcolumn=1,
)

ligo_o5b = interferometer(
    name="LIGO_O5b",
    doi="10.1088/0264-9381/32/7/074001",
    url="https://dcc.ligo.org/public/0203/T2500310/002/O5StrainCurves_freqabc.txt",
    location=((46.454801, 30.562894), (-119.407396, -90.774242)),
    arms_lenght=(4 * u.km),
    skiprows=1,
    asdcolumn=2,
)

ligo_o4 = interferometer(
    name="LIGO_O4",
    doi="10.1088/0264-9381/32/7/074001",
    url="https://dcc.ligo.org/public/0180/T2200043/003/aligo_O4high.txt",
    location=((46.454801, 30.562894), (-119.407396, -90.774242)),
    arms_lenght=(4 * u.km),
)

virgo = interferometer(
    name="Virgo",
    doi="10.1088/0264-9381/32/2/024001",
    url="https://tds.virgo-gw.eu/?call_file=25900_O5Stage2HighSensPSD.txt",
    location=(43.631389, 10.504444),
    arms_lenght=(3 * u.km),
    isPSD=True,
)

virgo_o5a = interferometer(
    name="Virgo_O5a",
    doi="10.1088/0264-9381/32/2/024001",
    url="https://tds.virgo-gw.eu/?call_file=25900_O5Stage1HighSensPSD.txt",
    location=(43.631389, 10.504444),
    arms_lenght=(3 * u.km),
    isPSD=True,
)

virgo_o5a_low = interferometer(
    name="Virgo_O5a_low",
    doi="10.1088/0264-9381/32/2/024001",
    url="https://tds.virgo-gw.eu/?call_file=25900_O5Stage1LowSensPSD.txt",
    location=(43.631389, 10.504444),
    arms_lenght=(3 * u.km),
    isPSD=True,
)

virgo_o5b_low = interferometer(
    name="Virgo_O5b_low",
    doi="10.1088/0264-9381/32/2/024001",
    url="https://tds.virgo-gw.eu/?call_file=25900_O5Stage2LowSensPSD.txt",
    location=(43.631389, 10.504444),
    arms_lenght=(3 * u.km),
    isPSD=True,
)

virgo_o4 = interferometer(
    name="Virgo_O4",
    doi="10.1088/0264-9381/32/2/024001",
    url="https://dcc.ligo.org/public/0180/T2200043/003/avirgo_O4high_NEW.txt",
    location=(43.631389, 10.504444),
    arms_lenght=(3 * u.km),
)

kagra = interferometer(
    name="KAGRA",
    doi="10.1038/s41550-018-0658-y",
    url="https://dcc.ligo.org/public/0180/T2200043/003/kagra_128Mpc.txt",
    location=(36.411944, 137.305833),
    arms_lenght=(3 * u.km),
)

kagra_o5 = interferometer(
    name="KAGRA_O5",
    doi="10.1038/s41550-018-0658-y",
    url="https://dcc.ligo.org/public/0180/T2200043/003/kagra_80Mpc.txt",
    location=(36.411944, 137.305833),
    arms_lenght=(3 * u.km),
)

kagra_o4 = interferometer(
    name="KAGRA_O4",
    doi="10.1038/s41550-018-0658-y",
    url="https://dcc.ligo.org/public/0180/T2200043/003/aligo_O4high.txt",
    location=(36.411944, 137.305833),
    arms_lenght=(3 * u.km),
)

ce = interferometer(
    name="CE",
    doi="10.3847/1538-4357/ac5f04",
    url="https://dcc.cosmicexplorer.org/public/0163/T2000017/009/ce_sensitivity.zip",
    location=(36.411944, 137.305833),
    arms_lenght=(40 * u.km),
    file="cosmic_explorer_strain.txt",
)

ce_20km = interferometer(
    name="CE_20km",
    doi="10.3847/1538-4357/ac5f04",
    url="https://dcc.cosmicexplorer.org/public/0163/T2000017/009/ce_sensitivity.zip",
    location=(36.411944, 137.305833),
    arms_lenght=(20 * u.km),
    file="cosmic_explorer_20km_strain.txt",
)

et = interferometer(
    name="ET",
    doi="10.1088/0264-9381/28/9/094013",
    url="https://gitlab.et-gw.eu/pub/et-sensitivity-curves/-/raw/main/ET2026a/15_km/totalET.txt?ref_type=heads",
    location=(36.411944, 137.305833),
    arms_lenght=(15 * u.km),
    norm_by_lenght=True,
)

et_10km = interferometer(
    name="ET_10km",
    doi="10.1088/0264-9381/28/9/094013",
    url="https://gitlab.et-gw.eu/pub/et-sensitivity-curves/-/raw/main/ET2026a/10_km/totalET.txt?ref_type=heads",
    location=(36.411944, 137.305833),
    arms_lenght=(10 * u.km),
    norm_by_lenght=True,
)

decigo = interferometer(
    name="DECIGO",
    doi="10.1103/PhysRevD.83.044011",
    url=decigo_asd,
    location=(0, 0),
    arms_lenght=1000 * u.km,
)

bdecigo = interferometer(
    name="BDECIGO",
    doi="10.1093/ptep/pty078",
    url=bdecigo_asd,
    location=(0, 0),
    arms_lenght=100 * u.km,
)

lisa = interferometer(
    name="LISA",
    doi="10.1093/ptep/pty078",
    url=lisa_asd,
    location=(0, 0),
    arms_lenght=2500000 * u.km,
)
