"""Real-browser regression for loading input examples and starting analysis."""
import argparse
import json
from pathlib import Path

from playwright.sync_api import expect, sync_playwright


def check(url, out):
    out.mkdir(parents=True, exist_ok=True)
    report = {}
    with sync_playwright() as pw, pw.chromium.launch() as browser:
        page = browser.new_page(viewport={"width": 1440, "height": 950})
        errors, posts = [], []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.context.on("request", lambda req: posts.append(req.url) if req.method == "POST" else None)
        page.goto(url)
        expect(page.locator("#demo-open")).to_be_visible()
        page.locator("#demo-open").click()
        expect(page.locator("#demo-dialog")).to_be_visible()
        page.screenshot(path=out / "demo-picker.png")
        page.keyboard.press("Escape")
        expect(page.locator("#demo-dialog")).not_to_be_visible()

        def load(name, mode, count):
            before = len(posts)
            page.goto(url)
            page.locator("#demo-open").click()
            if name == "duplicate":
                page.locator("#demo-dialog summary").click()
            if name == "gr-phosphate-glass":
                page.locator("#demo-gr-mode").select_option("mixture")
            page.locator(f"[data-example='{name}']").click()
            expect(page.locator("#demo-dialog")).not_to_be_visible(timeout=20000)
            expect(page.locator("#mode-" + mode)).to_have_attribute("aria-pressed", "true")
            if mode == "imaging":
                expect(page.locator("#image-status")).to_contain_text("示例已载入")
                expect(page.locator("#image-output")).to_be_empty()
            else:
                expect(page.locator("#status")).to_contain_text("示例已载入")
                expect(page.locator("#empty-state")).to_be_visible()
                expect(page.locator("#result-content")).not_to_be_visible()
                expect(page.locator("#file-controls details")).to_have_count(count)
            assert posts[before:] == [], (name, posts[before:])
            report[name] = {"mode": mode, "analysis_posts_on_load": 0, "input_files": count}

        for name, mode, count in [
            ("gr-cu2o", "search", 1), ("gr-phosphate-glass", "mixture", 1),
            ("oxide-mixture", "mixture", 1), ("ni-raw", "reduce", 2),
            ("glass", "reduce", 2), ("ni", "fit", 2), ("duplicate", "reduce", 2),
        ]:
            load(name, mode, count)
        load("esrf-lab6", "imaging", 1)
        page.screenshot(path=out / "demo-2d-loaded.png")
        def detector_step(operation):
            with page.expect_response(lambda response: response.url.endswith("/api/" + operation), timeout=55000) as res:
                page.locator("#i-" + operation).click()
            assert res.value.ok, res.value.text()[:450]
            return res.value.json()

        preview = detector_step("preview")
        assert preview["preview"]["source_width"] == 4439
        cal = detector_step("calibrate")
        assert cal["calibration"]["status"] == "passed", cal["calibration"]
        integrated = detector_step("integrate")
        assert len(integrated["curves"]["sample"]) > 1500
        report["esrf-lab6"].update({
            "preview_dimensions": [preview["preview"]["source_width"], preview["preview"]["source_height"]],
            "manual_calibration": cal["calibration"]["status"],
            "manual_integration_points": len(integrated["curves"]["sample"]),
        })
        page.screenshot(path=out / "demo-2d-run.png")

        load("gr-cu2o", "search", 1)
        with page.expect_response(lambda r: r.url.endswith("/api/search"), timeout=120000) as res:
            page.locator("#run-button").click()
        body = res.value.json()
        assert res.value.ok and body["ranked"][0]["id"] == "cod_1010941", body.get("error", body.get("status"))
        expect(page.locator("#charts canvas").first).to_be_visible()
        report["gr-cu2o"]["manual_search_rw"] = body["ranked"][0]["rw"]
        page.screenshot(path=out / "demo-crystal-run.png")

        before = len(posts)
        page.get_by_role("button", name="用这份数据比较单相与双相", exact=True).click()
        expect(page.locator("#mode-mixture")).to_have_attribute("aria-pressed", "true")
        expect(page.locator("#empty-state")).to_be_visible()
        expect(page.locator("#provenance")).to_contain_text("氧化亚铜实测")
        assert posts[before:] == []
        page.locator("#mode-search").click()
        expect(page.locator("#charts canvas").first).to_be_visible()
        report["gr-cu2o"]["switch_preserves_previous_results"] = True

        page.locator("#demo-open").click()
        page.once("dialog", lambda dialog: dialog.dismiss())
        with page.expect_response(lambda r: r.url.endswith("/api/examples/gr-phosphate-glass")):
            page.locator("[data-example='gr-phosphate-glass']").click()
        expect(page.locator("#demo-dialog")).to_be_visible()
        page.keyboard.press("Escape")
        expect(page.locator("#provenance")).to_contain_text("氧化亚铜实测")
        expect(page.locator("#charts canvas").first).to_be_visible()
        report["gr-cu2o"]["declined_replacement_preserves_results"] = True

        load("gr-phosphate-glass", "mixture", 1)
        page.screenshot(path=out / "demo-loaded.png")
        with page.expect_response(lambda r: r.url.endswith("/api/mixture"), timeout=120000) as res:
            page.locator("#run-button").click()
        body = res.value.json()
        assert res.value.ok and body["status"] == "no_candidate"
        expect(page.locator("#charts")).to_contain_text("6001 点")
        expect(page.locator("#export-fit")).to_have_count(0)
        report["gr-phosphate-glass"]["manual_mixture_status"] = body["status"]
        page.screenshot(path=out / "demo-glass-run.png")

        page.goto(url)
        page.locator("#demo-open").click()
        before = len(posts)
        with page.expect_popup() as popup:
            page.locator("#demo-dialog a[href='/sequence?demo=srfe']").click()
        single_workbench, page = page, popup.value
        page.on("pageerror", lambda e: errors.append(str(e)))
        expect(single_workbench.locator("#demo-dialog")).to_be_visible()
        expect(page.locator("#preview")).to_contain_text("数据已就绪 17 条", timeout=25000)
        expect(page.locator("#rows tr")).to_have_count(0)
        expect(page.locator("#run")).to_be_enabled()
        assert posts[before:] == []
        page.screenshot(path=out / "demo-sequence-loaded.png")
        report["srfe"] = {"frames": 17, "analysis_posts_on_load": 0}
        with page.expect_response(lambda r: r.url.endswith("/api/sequence") and r.request.method == "POST") as res:
            page.locator("#run").click()
        assert res.value.ok, res.value.text()
        report["srfe"]["manual_submission"] = res.value.status
        expect(page.locator("#cancel")).to_be_enabled(timeout=10000)
        with page.expect_response(lambda r: r.url.endswith("/cancel") and r.request.method == "POST") as cancel:
            page.locator("#cancel").click()
        assert cancel.value.ok
        expect(page.locator("#rows tr")).to_have_count(17)
        before = len(posts)
        page.locator("#example").click()
        expect(page.locator("#state")).to_contain_text("示例已载入")
        expect(page.locator("#rows tr")).to_have_count(0)
        expect(page.locator("#download")).not_to_be_visible()
        assert posts[before:] == []
        report["srfe"]["reload_clears_stale_results"] = True
        page.close()
        page = single_workbench
        page.keyboard.press("Escape")

        page.set_viewport_size({"width": 390, "height": 844})
        page.goto(url)
        page.locator("#demo-open").click()
        expect(page.locator("#demo-dialog")).to_be_visible()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=out / "demo-picker-mobile.png")
        assert not errors, errors
    (out / "browser.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    check(args.url, args.output)
