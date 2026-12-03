"""Size readouts and sublibrary highlighting work in offline reports."""
import math
from pathlib import Path
import sys,tempfile,os
from playwright.sync_api import expect, sync_playwright
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'workflow/scripts'))
from report_profiles import render_profiles_card
from report_sublibrary import scope_color


def check_dots(chart, pointer_x, scopes):
    dots = chart.locator('.profile-size-dot:visible')
    geometry = dots.evaluate_all("""dots => dots.map(dot => {
        const line = dot.closest('.profile-size-chart').querySelector(
            'polyline[data-scope="' + dot.dataset.scope + '"]');
        const box = dot.getBoundingClientRect();
        const center = new DOMPoint(box.x + box.width / 2, box.y + box.height / 2);
        const local = center.matrixTransform(line.getScreenCTM().inverse());
        return [dot.dataset.scope, center.x, line.isPointInStroke(local),
                getComputedStyle(dot).backgroundColor === getComputedStyle(line).stroke];
    })""")
    assert [scope for scope, *_ in geometry] == scopes, geometry
    for scope, x, on_curve, same_color in geometry:
        assert abs(x - pointer_x) < 1 and on_curve and same_color, (scope, x, on_curve, same_color)


def check_size_readout(page):
    chart = page.locator('.profile-size-chart')
    cursor = chart.locator('.profile-size-cursor')
    chart.scroll_into_view_if_needed()
    # Use the actual x tick positions, independently of the hover hit area.
    ticks = chart.locator("text[text-anchor='middle']").evaluate_all("""nodes =>
        Object.fromEntries(nodes.filter(n => /^[0-9,]+$/.test(n.textContent)).map(n => [
            n.textContent, new DOMPoint(n.x.baseVal[0].value, 0).matrixTransform(n.getScreenCTM()).x
        ]))""")
    plot = chart.locator('.profile-size-axis').bounding_box()
    y = round(plot['y'] + plot['height'] / 2)
    left, right = ticks['0'], ticks['5,000']
    both = ['lib01', 'lib02']
    for x, scopes in ((math.ceil(left), ['lib01']), (round((ticks['50'] + ticks['100']) / 2), both),
                      (round(ticks['300']), both), (round((ticks['300'] + ticks['500']) / 2), both),
                      (math.floor(right), ['lib01'])):
        page.mouse.move(x, y)
        expected = round(50 * math.expm1((x - left) / (right - left) * math.log1p(5000 / 50)))
        expect(cursor).to_be_visible()
        expect(cursor.locator('span')).to_have_text(f'{expected:,} bp')
        check_dots(chart, x, scopes)
        badge = cursor.locator('span').bounding_box()
        assert left - 1 <= badge['x'] and badge['x'] + badge['width'] <= right + 1
    page.emulate_media(media='print')
    expect(cursor).to_be_hidden()
    expect(chart.locator('.profile-size-dot:visible')).to_have_count(0)
    page.emulate_media(media='screen')
    page.mouse.move(round(ticks['500']), y)
    expect(cursor).to_be_visible()
    page.keyboard.press('Escape')
    expect(cursor).to_be_hidden()
    expect(chart.locator('.profile-size-dot:visible')).to_have_count(0)
    page.mouse.move(round(ticks['300']), y)
    expect(cursor).to_be_visible()
    page.mouse.move(round(ticks['300']), math.ceil(plot['y'] + plot['height']) + 3)
    expect(cursor).to_be_hidden()


with tempfile.TemporaryDirectory() as tmp:
 root=Path(tmp)
 for sid,start,bp,signal,end in [('lib01',0,100.6,100,5000),('lib02',50,103.2,60,2000)]:
  (root/f's.{sid}.full_library_profiles.tsv').write_text(f'size_bp\tlength_weighted_relative_signal\n{start}\t0\n{bp}\t{signal}\n{end}\t0\n')
 scopes=[{'scope_id':sid} for sid in ('total','lib01','lib02')]
 doc=render_profiles_card('s',scopes,['<section class="profile-scope">Details</section>']*3,root,root,asset_prefix='')
 (root/'index.html').write_text('<html><head><meta name="viewport" content="width=device-width"><meta http-equiv="Content-Security-Policy" content="default-src \'none\'; script-src \'unsafe-inline\'; style-src \'unsafe-inline\'; img-src \'self\' data:"></head><body>'+doc+'</body></html>')
 with sync_playwright() as p:
  for engine in sys.argv[1:] or ['chromium']:
   browser=getattr(p,engine).launch(**({'executable_path':os.environ['ONT_BROWSER_EXECUTABLE']} if os.environ.get('ONT_BROWSER_EXECUTABLE') else {}))
   for mobile in (False,True):
    page=browser.new_page(viewport={'width':390 if mobile else 1440,'height':900},has_touch=mobile,is_mobile=mobile)
    errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.goto((root/'index.html').as_uri())
    buttons=page.locator('.profile-comparison-legend button');lines=page.locator('.profile-size-chart polyline')
    assert buttons.count()==2 and lines.count()==2
    peaks = page.locator('.profile-size-peak')
    labels = [page.locator(f'.profile-size-peak[data-scope="{sid}"] text') for sid in ('lib01','lib02')]
    for label, value in zip(labels, ('101 bp', '103 bp')):
     expect(label).to_be_visible()
     expect(label).to_have_text(value)
    extents = [label.evaluate('e => { const b=e.getBBox(); return [b.x,b.x+b.width] }') for label in labels]
    assert extents[0][1] < extents[1][0]
    original=lines.evaluate_all('(es)=>es.map(e=>e.getAttribute("points"))')
    def opacities():
     page.wait_for_timeout(200)
     states = lines.evaluate_all('(es)=>es.map(e=>[e.dataset.scope,Number(getComputedStyle(e).opacity)])')
     marker_states = peaks.evaluate_all('(es)=>es.map(e=>[e.dataset.scope,Number(getComputedStyle(e).opacity)])')
     assert dict(marker_states) == dict(states)
     return [opacity for _,opacity in states]
    if mobile:
     page.locator('.profile-size-chart svg').tap()
     expect(page.locator('.profile-size-cursor')).to_be_hidden()
     expect(page.locator('.profile-size-dot:visible')).to_have_count(0)
     buttons.nth(1).tap();assert opacities()==[.12,1]
     buttons.nth(1).tap();assert opacities()==[1,1]
    else:
     check_size_readout(page)
     # Hover the rising edge of the first trace while reading its size.
     point=lines.first.evaluate("""line => {
         const a=line.points[0], b=line.points[1];
         const p=new DOMPoint(a.x+(b.x-a.x)*.8,a.y+(b.y-a.y)*.8).matrixTransform(line.getScreenCTM());
         return [p.x,p.y];
     }""")
     page.mouse.move(*point)
     expect(page.locator('.profile-size-cursor')).to_be_visible()
     assert opacities()==[1,.12]
     check_dots(page.locator('.profile-size-chart'), point[0], ['lib01','lib02'])
     page.set_viewport_size({'width':800,'height':900})
     check_size_readout(page)
     page.set_viewport_size({'width':1440,'height':900})
     buttons.first.hover();assert opacities()==[1,.12]
     page.mouse.move(0,0);assert opacities()==[1,1]
     page.keyboard.press('Tab');assert buttons.first.evaluate('(e)=>e===document.activeElement')
     assert opacities()==[1,.12]
     page.keyboard.press('Tab');assert opacities()==[.12,1]
     page.keyboard.press('Escape');assert opacities()==[1,1]
    if mobile:
     buttons.first.tap();assert opacities()==[1,.12]
     assert buttons.first.get_attribute('aria-pressed')=='true'
     page.touchscreen.tap(0,0);assert opacities()==[1,1]
     buttons.first.tap()
    else:
     # A mouse click must never pin a series after the pointer leaves.
     buttons.first.click();assert opacities()==[1,.12]
     assert buttons.first.get_attribute('aria-pressed')=='false'
     page.mouse.move(0,0);assert opacities()==[1,1]
     buttons.nth(1).click();page.mouse.move(0,0);assert opacities()==[1,1]
     buttons.first.hover()
    backgrounds=buttons.evaluate_all('(es)=>es.map(e=>getComputedStyle(e).backgroundColor)')
    assert backgrounds[0]!=backgrounds[1]
    assert buttons.first.evaluate('(e)=>e.style.getPropertyValue("--legend-tint")')==scope_color('lib01', 0)+'0f'
    page.emulate_media(media='print');assert opacities()==[1,1]
    page.emulate_media(media='screen')
    # Print layout can move the legend away from a stationary mouse pointer.
    if not mobile: buttons.first.hover()
    assert opacities()==[1,.12]
    assert lines.evaluate_all('(es)=>es.map(e=>e.getAttribute("points"))')==original
    assert page.locator('.comparison-size a').get_attribute('href')=='s.sublibraries.size_profiles.svg'
    assert 'profile-size-cursor' not in (root/'s.sublibraries.size_profiles.svg').read_text()
    assert not errors,errors
    page.close()
   browser.close();print(engine,'desktop, keyboard, touch, offline, print: OK')
