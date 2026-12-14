"""Offline Chromium regression for PDF-APP metadata, rejected curves and CSV units."""
import argparse
import csv
import gzip
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from playwright.sync_api import expect, sync_playwright


def verify(evidence):
    root = Path(__file__).resolve().parents[1]
    assets = root / "pdfapp/static"
    with TemporaryDirectory(dir=root/".runtime") as tmp, sync_playwright() as pw:
        directory = Path(tmp)
        # Replay actual UI assets through file://, with no HTTP service or API.
        html = (assets/"index.html").read_text().replace('="/static/', '="'+assets.as_uri()+'/')
        local = directory/"offline.html"
        local.write_text(html)
        browser = pw.chromium.launch()
        page = browser.new_page(accept_downloads=True)
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.set_default_timeout(7000)
        page.goto(local.as_uri())
        expect(page.locator("#mode-search")).to_have_attribute("aria-pressed","true")
        assert {".xye",".tsv"} <= set(page.locator("#input-gr_text").get_attribute("accept").split(","))

        def upload(text):
            page.locator("#input-gr_text").set_input_files(
                {"name":"same.gr","mimeType":"text/plain","buffer":text.encode()})
            page.wait_for_function("s=>current().files.gr_text?.text===s",arg=text)

        data="0 1\n0.1 2\n"
        upload("# Qmax = 30 A^-1\n"+data)
        expect(page.locator("#config-qmax")).to_have_value("30")
        upload("# Qmax = 30 nm^-1\n"+data)
        expect(page.locator("#config-qmax")).to_have_value("")
        upload(data)
        page.locator("#config-elements").fill("Cu,O")
        wire = page.evaluate("collectRequest(current()).request")
        assert wire == {"gr_text":data, "config":{"elements":"Cu,O"}}
        assert page.evaluate("observationRows('# start data\\n1 2 0.1 0.2\\n2 3 0.1 0.4',true)") == [[1,2,.1,.2],[2,3,.1,.4]]

        def reopen(encoded, active):
            page.locator("#project-file").set_input_files(
                {"name":"saved.json","mimeType":"application/json","buffer":encoded})
            expect(page.locator("#mode-"+active)).to_have_attribute("aria-pressed","true")
            expect(page.locator("#status")).to_contain_text("已打开项目")
            return json.loads(encoded)["workspaces"][active]["run"]

        def export(selector):
            with page.expect_download() as event:
                page.locator(selector).click()
            result = event.value
            result.save_as(directory/result.suggested_filename)
            return (directory/result.suggested_filename).read_bytes()

        def as_csv(data):
            header, *rows = csv.reader(io.StringIO(data.decode()))
            return header, [list(map(float,row)) for row in rows]

        cases=evidence/"m4s-051/predictions/cases"
        run=reopen((cases/"S03/search/project.json").read_bytes(),"search")
        model=run["result"]["ranked"][1]
        assert page.locator("#result-content").evaluate("n=>n.firstElementChild.id")=="charts"
        assert page.locator("#charts canvas").first.bounding_box()["y"]<page.viewport_size["height"]
        page.locator("#current-model").select_option(model["id"])
        expect(page.locator('[data-model-id="'+model["id"]+'"]')).to_have_attribute("aria-pressed","true")
        header, rows=as_csv(export("#export-fit"))
        assert header==["r_A","G_obs_A^-2","G_calc_A^-2","residual_A^-2"]
        assert rows==model["fit"]["curves"]["fit"]
        # Editing a new input cannot relabel or replace the previous run's exports.
        upload(data)
        expect(page.locator("#stale-results")).to_be_visible()
        assert export("#export-observed")==run["request"]["gr_text"].encode()
        saved=export("#save-project")
        page.locator("#mode-reduce").click()
        reopen(saved,"search")
        report=json.loads(export("#export-candidates"))
        assert report["selected_model_id"]==model["id"] and report["input_hashes"]==run["result"]["input_hashes"]
        expect(page.locator("#current-model")).to_have_value(model["id"])

        run=reopen((cases/"S47/mixture/project.json").read_bytes(),"mixture")
        assert run["result"]["status"]=="no_candidate" and run["result"]["single"]
        expect(page.locator("[data-model-id], #export-fit")).to_have_count(0)
        raw=run["request"]["gr_text"]
        orig=[[float(v) for v in line.split()] for line in raw.splitlines() if line.strip()]
        assert export("#export-observed")==raw.encode()
        obs_header, observed=as_csv(export("#export-observed-csv"))
        assert obs_header==["r_A","G_obs_A^-2"] and observed==orig
        plotted=page.evaluate("chartModels.get(document.querySelector('#charts canvas')).lines[0].rows")
        assert plotted==orig

        # Original measured GudrunX project exercises non-G(r) units and phase contributions.
        old=gzip.decompress((evidence/"m2-workbench/mixture.project.json.gz").read_bytes())
        run=reopen(old,"mixture")
        chosen=json.loads(export("#export-candidates"))["selected_model_id"]
        selected=next(v for v in run["result"]["single"]+run["result"]["pairs"] if v["id"]==chosen)
        measure_header, measures=as_csv(export("#export-observed-csv"))
        assert measure_header[:2]==["r_A","d_obs_input_units"]
        assert all(len(row)==len(measure_header) for row in measures)
        d_header, drows=as_csv(export("#export-fit"))
        assert d_header[:4]==["r_A","d_obs_input_units","d_calc_input_units","residual_input_units"]
        assert [r[:4] for r in drows]==selected["curves"]["fit"]
        if len(selected["phases"])==2:
            assert [r[4:] for r in drows]==[r[1:] for r in selected["curves"]["contributions"]]
        assert not errors,errors
        browser.close()
        return {"S03_selected":model["id"],"S03_fit_points":len(rows),"S47_measured_points":len(orig),
                "GudrunX_fit_points":len(drows),"page_errors":errors}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--evidence",required=True,type=Path)
    print(json.dumps(verify(parser.parse_args().evidence),ensure_ascii=False,indent=2))
