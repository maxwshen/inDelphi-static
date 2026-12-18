"""Browser integration: serve public/ at localhost:18765; requires Playwright Chromium."""
import os
from playwright.sync_api import sync_playwright

with sync_playwright() as p:
    engine=os.environ.get('INDELPHI_TEST_BROWSER', 'chromium')
    browser=getattr(p,engine).launch(headless=True, **({'args':['--no-sandbox']} if engine=='chromium' else {}))
    page=browser.new_page(viewport={'width':1200,'height':900}, accept_downloads=True)
    errors=[]
    requests=[]
    page.on('pageerror', lambda e: errors.append(str(e)))
    page.on('request', lambda r: requests.append(r.url))
    page.goto('http://127.0.0.1:18765/', wait_until='networkidle')
    page.wait_for_selector('#summary tr',timeout=30000)
    assert page.locator('#summary tr').count()==11
    assert page.locator('#results').is_visible()
    assert page.locator('#summary tr').nth(1).locator('td').nth(2).inner_text()=='23.7'
    frames=page.locator('#frame-chart').evaluate('(e) => e.data[0].y')
    assert abs(frames[0]-10.3130245194)<1e-8
    assert abs(frames[1]-43.0916053913)<1e-8
    assert abs(frames[2]-46.5953700892)<1e-8
    assert page.locator('#frame-chart').evaluate('(e) => e._fullLayout.xaxis.type')=='category'
    assert page.locator('.comparison').count()==3
    assert page.locator('.comparison>div').first.evaluate('(e) => e._fullLayout.width <= e.clientWidth + 1')
    assert all(u.startswith('http://127.0.0.1:18765/') for u in requests),requests
    page.screenshot(path='/tmp/indelphi-screenshot.png',full_page=True)
    page.get_by_role('button',name='HEK293').click()
    assert page.locator('#current-cell').inner_text()=='HEK293'
    before=page.locator('#left').input_value()
    page.get_by_role('button',name='Move cut left').click()
    assert len(page.locator('#left').input_value())==len(before)-1
    page.get_by_role('button',name='Next PAM').click()
    sequence=page.locator('#left').input_value()+page.locator('#right').input_value()
    cut=len(page.locator('#left').input_value())
    assert sequence[cut+4:cut+6]=='GG'
    page.get_by_role('button',name='🔃 strand').click()
    assert page.locator('#results').is_visible()
    share=page.locator('#share').get_attribute('href')
    expected_left=page.locator('#left').input_value()
    page.goto(share,wait_until='networkidle')
    assert page.locator('#current-cell').inner_text()=='HEK293'
    assert page.locator('#left').input_value()==expected_left
    before_count=page.locator('#all-outcomes tr').count()
    page.get_by_label('Minimum frequency').fill('10')
    assert page.locator('#all-outcomes tr').count()<before_count
    with page.expect_download() as download:
        page.get_by_role('button',name='Download summary statistics').click()
    assert download.value.suggested_filename=='inDelphi_summary.csv'
    with page.expect_download() as download:
        page.get_by_role('button',name='Download table of inDelphi genotype predictions').click()
    assert download.value.suggested_filename=='inDelphi_predictions.csv'
    page.locator('#left').fill('ACGT!')
    page.wait_for_timeout(600)
    assert not page.locator('#results').is_visible()
    assert 'Only A, C, G and T' in page.locator('#status').inner_text()
    assert not errors, errors
    assert page.request.get('http://127.0.0.1:18765/guide.html').status==200
    assert page.request.get('http://127.0.0.1:18765/about.html').status==200
    mobile=browser.new_page(viewport={'width':390,'height':844})
    mobile.goto('http://127.0.0.1:18765/',wait_until='networkidle')
    mobile.wait_for_selector('#summary tr')
    assert mobile.locator('#results').is_visible()
    boxes=mobile.evaluate("""() => {const a=document.querySelector('.cell-row>span').getBoundingClientRect(),b=document.querySelector('#cells').getBoundingClientRect();return [a.bottom,b.top]}""")
    assert boxes[1]>=boxes[0]-1, boxes
    mobile.screenshot(path='/tmp/indelphi-mobile.png',full_page=True)
    assert mobile.evaluate('document.documentElement.scrollWidth <= window.innerWidth+1')
    print('Desktop and mobile interactions, local-only prediction requests, charts, filters, sharing, validation and downloads passed.')
    browser.close()
