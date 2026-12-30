"""Check Mode visibility on the running synthetic Overview (Playwright with Chromium)."""

import os

from playwright.sync_api import sync_playwright


with sync_playwright() as playwright:
    browser = playwright.chromium.launch(channel=os.getenv("BROWSER_CHANNEL"))
    page = browser.new_page()
    overlaps = []
    for width, height in [(1280, 800), (1440, 900), (390, 844)]:
        page.set_viewport_size({"width": width, "height": height})
        page.goto(f"http://127.0.0.1:{os.getenv('PORT', '8501')}/?embed=true")
        page.get_by_text("Inspect stage", exact=True).wait_for()
        page.evaluate("document.fonts.ready")
        top = page.get_by_text("Mode", exact=True).evaluate("""label => {
            const range = document.createRange();
            range.selectNodeContents(label);
            return range.getBoundingClientRect().top;
        }""")
        bottom = page.get_by_test_id("stHeader").evaluate("header => header.getBoundingClientRect().bottom")
        print(f"{width}x{height}: Mode top {top}, header bottom {bottom}")
        if top < bottom:
            overlaps.append(width)
    browser.close()
    assert not overlaps, f"Header covers Mode at widths {overlaps}"
