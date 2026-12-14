"""Exercise the optimized standalone workbench with the built-in experimental demos."""
import csv
import hashlib
import io
import json
import sys
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


def check(base, output):
    output.mkdir(parents=True, exist_ok=True)
    results = {}
    with sync_playwright() as pw, pw.chromium.launch() as browser:
        page = browser.new_page(viewport={"width": 1440, "height": 940}, accept_downloads=True)
        page.set_default_timeout(12000)
        page_errors, post_requests = [], []
        page.on("pageerror", lambda error: page_errors.append(str(error)))
        page.on("request", lambda request: post_requests.append(request.url) if request.method == "POST" else None)

        def load(name, mode, choice=None):
            page.goto(base, wait_until="domcontentloaded")
            before = len(post_requests)
            page.locator("#demo-open").click()
            if choice:
                page.locator("#demo-gr-mode").select_option(choice)
            if name == "duplicate":
                page.locator("#demo-dialog summary").click()
            page.locator(f"[data-example='{name}']").click()
            expect(page.locator("#demo-dialog")).not_to_be_visible(timeout=25000)
            expect(page.locator("#mode-" + mode)).to_have_attribute("aria-pressed", "true")
            assert before == len(post_requests)
            expect(page.locator("#empty-state")).to_be_visible()
            expect(page.locator("#file-controls summary").first).to_be_visible()
            results.setdefault(name, {"mode": mode, "post_on_load": 0})
            return output / name

        def run(path, button="#run-button", status=200):
            with page.expect_response(lambda resp: resp.url.endswith("/api/" + path) and resp.request.method == "POST",
                                      timeout=150000) as event:
                page.locator(button).click()
            reply = event.value
            assert reply.status == status, reply.text()[:600]
            expect(page.locator("#run-button")).to_be_enabled(timeout=25000)
            return reply.json()

        def export(selector, folder, filename=None):
            folder.mkdir(parents=True, exist_ok=True)
            with page.expect_download() as event:
                page.locator(selector).first.click()
            loaded = event.value
            target = folder / (filename or loaded.suggested_filename)
            loaded.save_as(target)
            data = target.read_bytes()
            assert len(data) > 20, target
            return data

        def rows(blob):
            r = csv.reader(io.StringIO(blob.decode("utf-8-sig")))
            header, *values = r
            return header, [[float(v) for v in row] for row in values]

        def snapshot(folder):
            folder.mkdir(parents=True, exist_ok=True)
            page.screenshot(path=folder / "result.png", full_page=True)

        def png(folder):
            image = export(".chart-download", folder)
            assert image[:8] == bytes.fromhex("89504e470d0a1a0a")
            return len(image)

        def fit_outputs(folder, body):
            expect(page.locator("#result-overview")).to_contain_text("Rw")
            expected = body["curves"]["fit"]
            header, data = rows(export("#export-fit-result", folder))
            assert data == expected and header == ["r_A", "G_obs_A^-2", "G_calc_A^-2", "residual_A^-2"]
            assert export("#export-refined-structure", folder).decode() == body["refined_structure"]
            record = json.loads(export("#export-run-record", folder))
            assert record["result"]["input_hashes"] == body["input_hashes"]
            project = json.loads(export("#save-project", folder))
            assert project["workspaces"]["fit"]["run"]["result"]["summary"]["rw"] == body["summary"]["rw"]
            png(folder)
            return len(data)

        folder = load("gr-cu2o", "search", "search")
        expect(page.locator("#input-readiness")).to_contain_text("输入已就绪")
        expect(page.locator("#config-qmax")).to_have_value("30")
        body = run("search")
        assert body["ranked"][0]["id"] == "cod_1010941"
        page.locator("#current-model").select_option("cod_9008961")
        target = body["ranked"][1]
        _, actual = rows(export("#export-fit", folder))
        assert actual == target["fit"]["curves"]["fit"]
        record = json.loads(export("#export-candidates", folder))
        assert len(rows(export("#export-observed-csv", folder))[1]) == 6001
        project = export("#save-project", folder)
        saved = folder / "reopen.json"
        saved.write_bytes(project)
        png(folder)
        snapshot(folder)
        page.goto(base)
        page.locator("#project-file").set_input_files(saved)
        expect(page.locator("#current-model")).to_have_value("cod_9008961")
        results["gr-cu2o"].update(rw=body["ranked"][0]["rw"], fit_points=len(actual), selected_model_reopened=target["id"])

        folder = load("gr-phosphate-glass", "mixture", "mixture")
        body = run("mixture")
        assert body["status"] == "no_candidate"
        expect(page.locator("#candidate-selection")).to_contain_text("仅显示实测曲线")
        expect(page.locator("#export-fit")).to_have_count(0)
        _, points = rows(export("#export-observed-csv", folder))
        assert len(points)==6001 and points[0][0]==0 and points[-1][0]==60
        png(folder)
        export("#export-candidates", folder)
        snapshot(folder)
        results["gr-phosphate-glass"].update(status=body["status"], points=len(points))

        folder = load("oxide-mixture", "mixture")
        expect(page.locator("#config-pdf_convention")).to_have_value("gudrunx-dofr")
        body = run("mixture")
        assert body["status"] == "candidate_pair_supported" and body["weight_fraction"]["values"] is None
        best = next(pair for pair in body["pairs"] if pair["id"]==body["best_pair"])
        hdr, actual = rows(export("#export-fit", folder))
        assert len(hdr)==6 and [row[:4] for row in actual] == best["curves"]["fit"]
        assert [row[4:] for row in actual] == [row[1:] for row in best["curves"]["contributions"]]
        png(folder)
        snapshot(folder)
        results["oxide-mixture"].update(status=body["status"], rw=best["rw"], points=len(actual), reported_fractions=False)

        for name in ("ni-raw", "glass"):
            folder = load(name, "reduce")
            body = run("reduce")
            assert body["curves"]["pdf"] and body["curves"]["reciprocal"]
            record = json.loads(export("#export-run-record", folder))
            assert record["result"]["curves"] == body["curves"]
            assert rows(export("#export-reduced-pdf-csv", folder))[1] == body["curves"]["pdf"]
            assert rows(export("#export-reduced-reciprocal", folder))[1] == body["curves"]["reciprocal"]
            original = export("#export-reduced-gr", folder)
            assert original.startswith(b"# Qmax =")
            assert [[float(v) for v in row.split()] for row in original.splitlines()[1:]] == body["curves"]["pdf"]
            png(folder)
            snapshot(folder)
            expect(page.locator("#result-overview")).to_contain_text("变换 Q 区间")
            before = len(post_requests)
            page.locator("#reduced-next").select_option("search")
            expect(page.locator("#mode-search")).to_have_attribute("aria-pressed", "true")
            expect(page.locator("#file-controls")).to_contain_text("-reduced.gr")
            expect(page.locator("#empty-state")).to_be_visible()
            assert len(post_requests)==before
            results[name].update(qmax=body["summary"]["qmax"], q_points=len(body["curves"]["reciprocal"]),
                                 g_points=len(body["curves"]["pdf"]), handoff="ready")

        folder = load("ni", "fit")
        expect(page.locator("#advanced-settings")).not_to_have_attribute("open", "")
        page.locator("#advanced-settings summary").click()
        expect(page.locator("#config-refine_adp")).to_be_checked()
        body = run("fit")
        assert abs(body["summary"]["rw"]-0.07005191372072914)<1e-8
        results["ni"].update(rw=body["summary"]["rw"], points=fit_outputs(folder,body))
        snapshot(folder)

        folder = load("duplicate", "reduce")
        expect(page.locator("#input-readiness")).to_contain_text("两份文件内容相同")
        body = run("reduce",status=422)
        assert body["error"]["code"]=="identical_sample_background"
        expect(page.locator("#status")).to_contain_text("完全相同")
        expect(page.locator("#file-controls summary")).to_have_count(2)
        expect(page.locator("#run-exports")).not_to_be_visible()
        snapshot(folder)
        results["duplicate"].update(status="expected_rejection", error=body["error"]["code"])

        page.goto(base, wait_until="domcontentloaded")
        gr_file = (Path(__file__).resolve().parents[1] / "demo_inputs/S03.gr").read_text()
        data_transfer = page.evaluate_handle("""text => {
          const transfer = new DataTransfer();
          transfer.items.add(new File([text], 'manual.gr', {type:'text/plain'}));
          return transfer;
        }""", "# Qmax = 30 A^-1\n" + gr_file)
        before = len(post_requests)
        page.locator("#file-controls .file-card").dispatch_event("drop", {"dataTransfer": data_transfer})
        expect(page.locator("#file-controls")).to_contain_text("6001 个数值点")
        expect(page.locator("#config-qmax")).to_have_value("30")
        expect(page.locator("#input-readiness")).to_contain_text("请填写已知元素")
        assert len(post_requests) == before
        results["gr-cu2o"]["manual_drop_autofills_header_qmax"] = True

        page.set_viewport_size({"width": 390, "height": 844})
        load("gr-cu2o","search","search")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=output / "mobile-import.png", full_page=True)
        assert not page_errors, page_errors
    (output / "main-workflows.json").write_text(json.dumps(results, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    check(sys.argv[1], Path(sys.argv[2]))
