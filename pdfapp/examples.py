"""Load verified experimental inputs for the workbench examples."""

from hashlib import sha256
import json
from pathlib import Path

from .common import InputError


ROOT = Path(__file__).resolve().parents[1]
GLASSURE = "https://raw.githubusercontent.com/CPrescher/Glassure/6c28c3d249412de8ec398e82a6f85965126badc1/tests/data/"
WEBPDF = "https://raw.githubusercontent.com/hirokiyamada1991/WebPDF/d08366c19aaf224c2e12da87ad39482d60828b25/example_data/"
ASSETS = {
    "Ni-xray.gr": (
        "https://www.diffpy.org/diffpy.pdffit2/_downloads/85ac69738d68cc2e3c9285cda5d05d58/Ni-xray.gr",
        "1790163d41f9442fc746f8e0f0063c7fb669db0a2383e2ea1f75e3bddf680d9d",
    ),
    "Ni.stru": (
        "https://www.diffpy.org/diffpy.pdffit2/_downloads/013300f3620019485548697445e5b47a/Ni.stru",
        "2da02da1c7e28b9d025a4f78c284e2ff8b495cddd3f2bddbbe6a9ff032637a20",
    ),
    "SiO2.xy": (GLASSURE + "SiO2.xy", "4d71112120010f12faea5a507af1f47ab31d030033d53221e2d4220d07afffe1"),
    "SiO2_bkg.xy": (GLASSURE + "SiO2_bkg.xy", "80316f30d6ec42ae985e720c4dced9bfda1d9344b9077387d5fddb438b1ea8f6"),
    "WebPDF-silica.xy": (WEBPDF + "example_silica.xy", "0acc7d3bea71d2a5d55943695fe4e9cc34731230ef9117f612dc952e6ff9f658"),
    "WebPDF-background.xy": (WEBPDF + "example_data_bg.xy", "0acc7d3bea71d2a5d55943695fe4e9cc34731230ef9117f612dc952e6ff9f658"),
}


def read_asset(filename):
    try:
        data = (ROOT / "example_cache" / filename).read_bytes()
    except OSError as exc:
        raise InputError("example_unavailable", "该示例文件未准备。请按项目说明校验示例缓存。") from exc
    if sha256(data).hexdigest() != ASSETS[filename][1]:
        raise InputError("example_hash", "示例文件校验不通过。请重新准备上游版本。")
    return data.decode("utf-8-sig")


# The OSCARS entries are provided in the internal research preview (CC BY-NC 4.0).
GR_DEMOS = {
    "gr-cu2o": ("S03.gr", "氧化亚铜实测 G(r)", "Cu,O", "OSCARS / Bio-Sourced Concretes",
                "69c6c90b-321c-4ec3-980c-cb1ee0f1e871", "8c744347f874edb699dea78146a3fe4766baf910256b08a037b1586ea618bd5a"),
    "gr-phosphate-glass": ("S47.gr", "磷酸盐玻璃实测 G(r)", "Ca,Na,O,P", "OSCARS / University of Surrey",
                           "9c382f80-f99b-442b-a198-1be05e4af555", "89fa7b0635de69be22e39dfa99e3b7eb9fd50480e84a0334813fa9d14b894d11"),
}


def load_gr_demo(name):
    filename, title, elements, contributor, entry, expected = GR_DEMOS[name]
    try:
        raw = (ROOT / "demo_inputs" / filename).read_bytes()
    except OSError as exc:
        raise InputError("example_unavailable", "示例实测文件尚未准备。") from exc
    if sha256(raw).hexdigest() != expected:
        raise InputError("example_hash", "示例实测文件校验未通过。")
    return {
        "mode": "search", "modes": ["search", "mixture"], "title": title,
        "provenance": f"{contributor} · CC BY-NC 4.0 · 原始数据截取 0–60 Å · Qmax 取自测量记录",
        "sources": {"dataset": f"https://app.momentum-transfer.com/database/entries/{entry}/"},
        "names": {"gr_text": filename},
        "gr_text": raw.decode("utf-8"),
        "config": {"elements": elements, "qmax": 30.0, "rmin": 1.5, "rmax": 10.0},
    }


def installed_examples():
    """Optional datasets are installed separately. load_example checks their bytes."""
    nickel = ROOT / "webpdf/cases/01-Ni-synchrotron"
    cache = ROOT / "example_cache"
    extra = {
        "ni-raw": [nickel / "provenance.json", nickel / "original/Ni-08mm-600s.dat",
                   nickel / "original/Capi-600s.dat"],
        "oxide-mixture": [cache / "SnO2_2MoO3_dofr.xye"],
        "duplicate": [cache / "WebPDF-silica.xy", cache / "WebPDF-background.xy"],
        **{name: [ROOT / "demo_inputs" / record[0]] for name, record in GR_DEMOS.items()},
    }
    return [name for name, paths in extra.items() if all(p.is_file() for p in paths)]


def load_example(name):
    if name == "gr-ni":
        return {
            "mode": "search", "modes": ["search", "mixture"], "title": "金属镍 · 仅实验曲线",
            "provenance": "DiffPy PDFfit2 · Ni-xray.gr",
            "names": {"gr_text": "Ni-xray.gr"}, "gr_text": read_asset("Ni-xray.gr"),
            "config": {"elements": "Ni", "qmax": 30.0, "rmin": 1.5, "rmax": 19.99},
        }
    if name in GR_DEMOS:
        return load_gr_demo(name)
    if name == "oxide-mixture":
        filename = "SnO2_2MoO3_dofr.xye"
        source = "https://topas.webspace.durham.ac.uk/tutorial_pdf_sno2/"
        try:
            data = (ROOT / "example_cache" / filename).read_bytes()
        except OSError as exc:
            raise InputError("example_unavailable", "双相教学数据尚未就绪。") from exc
        if sha256(data).hexdigest() != "2a4ebccec22a44306f19face28a614f5292465b7e803ff92f51ec6877444a212":
            raise InputError("example_hash", "双相示例与冻结数据不一致。")
        return {"mode":"mixture", "title":"Diamond 氧化物混合样", "gr_text":data.decode(),
                "provenance":"Durham / Diamond I15-1 实测，GudrunX d(r)。称量仅用作实验对照。",
                "sources":{"tutorial":source}, "names":{"gr_text":"measurement.xye"},
                "config":{"elements":"Mo,O,Sn","rmin":1.5,"rmax":10,"qmax":0,"qdamp":0.08,"qbroad":0,
                          "pdf_convention":"gudrunx-dofr","window":"soper-lorch","soper_lorch_width":0.08}}
    if name == "ni-raw":
        directory = ROOT / "webpdf" / "cases" / "01-Ni-synchrotron"
        try:
            source = json.loads((directory / "provenance.json").read_bytes())
            files = {}
            for role, name, expected in (
                ("sample", "Ni-08mm-600s.dat", "74831708a619a5223c4035c172ef172828218959b206acb6130a3550a57e9f88"),
                ("background", "Capi-600s.dat", "7b2eeff9455ae9242df101dea34e3fe57aa1315603e4586730f90ef59351ff30"),
            ):
                data = (directory / "original" / name).read_bytes()
                if sha256(data).hexdigest() != expected:
                    raise InputError("example_hash", "一维实测文件校验未通过。")
                files[role + "_text"] = data.decode("utf-8")
        except (OSError, ValueError) as exc:
            raise InputError("example_unavailable", "Ni 原始数据尚未就绪。") from exc
        return {"mode": "reduce", "title": "Ni 一维实测 · 112.8 keV",
                "provenance": "同次实验样品与毛细管本底，作者教学数据。质量密度由作者原子数密度换算。",
                "sources": source, **files,
                "names": {"sample_text": "sample.dat", "background_text": "background.dat"},
                "config": {"axis": "two_theta", "axis_unit": "degrees",
                           "wavelength": 12.398419843320026 / 112.8, "composition": "Ni",
                           "density": 0.09132 * 58.6934 * 1e24 / 6.02214076e23,
                           "background_scale": 1.0, "qmin": 1.0, "qmax": 22.7,
                           "rmax": 20.0, "rstep": 0.01, "window": "none"}}
    if name == "ni":
        return {
            "mode": "fit", "title": "Ni 小盒精修", "provenance": "DiffPy PDFfit2 1.6.0 官方例程 2",
            "pdf_text": read_asset("Ni-xray.gr"), "structure_text": read_asset("Ni.stru"),
            "config": {
                "rmin": 1.5, "rmax": 19.99, "rstep": 0.01, "qmax": 30.0,
                "qdamp": 0.01, "qbroad": 0.0, "scale": 1.0, "delta2": 0.0,
                "refine_scale": True, "refine_lattice": True, "refine_adp": True,
                "refine_delta2": True, "refine_qdamp": True,
            },
        }
    config = {
        "axis": "q", "axis_unit": "1/angstrom", "composition": "SiO2", "density": 2.9,
        "background_scale": 1.0, "qmin": 1.0, "qmax": 17.0, "rmax": 20.0,
        "rstep": 0.02, "window": "none",
    }
    if name == "glass":
        return {
            "mode": "reduce", "title": "硅玻璃归约",
            "provenance": "Glassure 测试数据，2.9 g/cm³ 是测试配方值",
            "sample_text": read_asset("SiO2.xy"), "background_text": read_asset("SiO2_bkg.xy"),
            "config": config,
        }
    if name == "duplicate":
        return {
            "mode": "reduce", "title": "重复本底负例", "provenance": "WebPDF 同字节样品与本底，仅用于错误输入验证",
            "sample_text": read_asset("WebPDF-silica.xy"), "background_text": read_asset("WebPDF-background.xy"),
            "config": {**config, "axis": "two_theta", "axis_unit": "degrees"},
        }
    raise InputError("unknown_example", "未找到该示例。")
