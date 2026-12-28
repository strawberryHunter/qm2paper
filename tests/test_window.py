"""The window, used like a person would, in real browsers.

    pip install playwright && python -m playwright install
    python -m unittest tests/test_window.py

Without Playwright these tests are skipped. QM2PAPER_TEST_BROWSERS names the browsers, for example "webkit msedge chrome";
webkit is the engine of Safari. QM2PAPER_TEST_PICTURES is a folder for pictures of what was seen.
"""
import base64
import io
import json
import os
import pathlib
import re
import shlex
import signal
import socket
import subprocess
import sys
import time
import unittest
import zipfile
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_qm2paper as base
from test_qm2paper import chain, gau, qp

try:
    from playwright.sync_api import sync_playwright
except ImportError:
    sync_playwright = None

BROWSERS, PICTURES = os.environ.get('QM2PAPER_TEST_BROWSERS'), os.environ.get('QM2PAPER_TEST_PICTURES')


def free_port():
    with socket.socket() as s:
        s.bind(('127.0.0.1', 0))
        return s.getsockname()[1]


LAST_NUMBER = """all => all.map(e => { const m = /:[0-9]+$/.exec(e.textContent), w = document.createTreeWalker(e, 4), r = document.createRange(); let n, last; while (n = w.nextNode()) last = n;
    if (!m) return ''; r.setStart(last, last.data.length - m[0].length + 1); r.setEnd(last, last.data.length); return new Set([...r.getClientRects()].map(x => Math.round(x.top))).size })"""      # on how many lines it is


class Clicks:
    """The tests of one browser."""

    @classmethod
    def setUpClass(cls):
        if not sync_playwright:
            raise unittest.SkipTest('needs Playwright')
        cls.play = sync_playwright().start()
        cls.addClassCleanup(cls.play.stop)
        try:
            cls.browser = getattr(cls.play, cls.engine).launch() if hasattr(cls.play, cls.engine) else cls.play.chromium.launch(channel=cls.engine)
        except Exception as e:
            if BROWSERS:
                raise
            raise unittest.SkipTest('%s does not start: %s' % (cls.engine, str(e).strip().split('\n')[0]))
        cls.addClassCleanup(cls.browser.close)

    def run_program(self, *arguments, cwd=None, **env):
        """Start the program as in a terminal and give the address it prints."""
        quiet = {k: v for k, v in os.environ.items() if k not in ('DISPLAY', 'WAYLAND_DISPLAY', 'SSH_CONNECTION')}
        self.program = program = subprocess.Popen([sys.executable, '-u', qp.__file__, *arguments], cwd=cwd or self.dir, env=dict(quiet, **dict({'BROWSER': base.NO_BROWSER}, **env)),
                                                  stdout=subprocess.PIPE, text=True)
        self.addCleanup(self.stop, program)
        return next(x.strip() for x in program.stdout if 'http://' in x)

    def start(self, *arguments, size=(1440, 900), **more):
        """Open the window."""
        address = self.run_program(*arguments, **more)
        context = self.browser.new_context(viewport={'width': size[0], 'height': size[1]})
        self.addCleanup(context.close)
        self.page, self.errors = context.new_page(), []
        self.page.set_default_timeout(20000)
        self.page.on('pageerror', lambda e: self.errors.append(str(e)))
        self.page.on('console', lambda m: self.errors.append(m.text) if m.type == 'error' and 'status of 400' not in m.text and 'favicon' not in m.text else None)
        self.page.goto(address)
        return self.page

    def stop(self, program):
        if program.poll() is None:
            program.send_signal(signal.SIGINT) if os.name != 'nt' else program.terminate()
            program.communicate()

    def tearDown(self):
        if getattr(self, 'errors', None):
            self.fail('the page complained: %s' % self.errors)

    def becomes(self, ask, want):
        """Wait until the window shows it."""
        end, got = time.monotonic() + 10, None
        while time.monotonic() < end:
            try:
                got = ask()
            except Exception as e:                              # the paper is just being exchanged
                got = e
            if got == want:
                return
            self.page.wait_for_timeout(50)
        self.picture('failed')
        self.assertEqual(got, want)

    def picture(self, name):
        if PICTURES:
            os.makedirs(PICTURES, exist_ok=True)
            self.page.screenshot(path=os.path.join(PICTURES, '%s_%s_%s.png' % (self.engine, self._testMethodName[5:], name)))

    def names(self):
        return self.page.eval_on_selector_all('.row input', 'all => all.map(x => x.value)')

    def values(self):
        return self.page.eval_on_selector_all('.row output:first-of-type', 'all => all.map(x => x.value)')

    def paper(self):
        """The paper that is shown, once it has every change. Before that the left column is exchanged too, and a click may miss."""
        self.becomes(lambda: self.page.evaluate("edits === made && !sending && !document.querySelector('#stage iframe').className"), True)
        return self.page.query_selector('#stage iframe').content_frame()

    def text(self, selector='main'):
        return re.sub(r'\s+', ' ', self.paper().inner_text(selector)).strip()

    def says(self, words):
        self.becomes(lambda: words in self.text(), True)

    def opened(self, names=('R', 'TS', 'P'), values=('0.0', '18.8', '−6.3')):
        self.becomes(self.names, list(names))
        self.becomes(self.values, list(values))
        self.paper()

    PMF, KIN = base.Interface.PMF, base.Interface.KIN

    def write(self, name, text):
        os.makedirs(os.path.dirname(self.at(name)), exist_ok=True)
        with open(self.at(name), 'w', encoding='utf-8') as f:
            f.write(text)

    def figures(self):
        return self.page.eval_on_selector_all('[data-key^=figure]', 'all => all.map(x => x.value)')

    def drawn(self, words):
        """Wait until the first figure says it."""
        self.becomes(lambda: words in self.paper().eval_on_selector('figure svg', 'e => [...e.querySelectorAll("text")].map(x => x.textContent).join(" | ")'), True)

    # ---- the way to the paper

    def test_from_the_list_of_folders_to_the_paper(self):
        self.reaction()
        os.makedirs(self.at('empty'))
        with open(self.at('numbers.json'), 'w', encoding='utf-8') as f:
            json.dump({'energy': 'G', 'states': {'A': 0, 'TS': 21.5, 'B': -3}}, f)
        self.write('pmf.csv', self.PMF)
        page, inside = self.start(), lambda: page.eval_on_selector_all('.list button', 'all => all.map(x => x.innerText.replace(/\\s+/g, " ").trim())')
        self.becomes(inside, ['Up', 'empty', 'P 2', 'R 3', 'TS 2', 'numbers.json', 'pmf.csv'])
        self.assertEqual(os.path.realpath(page.input_value('aside form input')), os.path.realpath(self.dir))
        self.picture('start')
        page.click('.list button:has-text("empty")')
        self.becomes(inside, ['Up'])
        page.click('.foot button')
        self.becomes(lambda: page.inner_text('#wrong').endswith('is empty.'), True)
        page.click('.list button:has-text("Up")')
        self.becomes(lambda: len(inside()), 7)
        page.fill('aside form input', self.at('nowhere'))
        page.press('aside form input', 'Enter')
        self.becomes(lambda: page.inner_text('aside .wrong').startswith('Folder not found'), True)
        page.fill('aside form input', self.dir)
        page.press('aside form input', 'Enter')
        self.becomes(lambda: page.query_selector('aside .wrong'), None)
        page.click('.list button:has-text("numbers.json")')
        self.opened(('A', 'TS', 'B'), ('0.0', '21.5', '−3.0'))
        page.click('#again')
        page.click('.list button:has-text("pmf.csv")')
        self.becomes(self.figures, ['PMF against CV'])
        page.click('#again')
        self.becomes(lambda: len(inside()), 7)
        page.click('.foot button')
        self.opened()
        self.assertEqual(os.path.realpath(page.inner_text('#where')), os.path.realpath(self.dir))
        self.picture('paper')

    def test_the_example(self):
        page = self.start()
        page.click('#example')
        self.becomes(lambda: 'TS' in self.names(), True)
        self.assertIn('Computational methods', self.text())
        self.assertGreater(len(self.paper().query_selector_all('figure svg')), 1)
        self.picture('paper')

    def test_the_browser_that_opens_by_itself(self):
        """Its command can be seen by everybody on the computer, so the address in it is not the one with the secret."""
        note = self.at('note')
        with open(self.at('browser.py'), 'w', encoding='utf-8') as f:
            f.write('import os, sys\nwith open(%r, "w") as f:\n    f.write(sys.argv[1])\nos.rename(%r, %r)\n' % (note + '.part', note + '.part', note))
        page = self.start('--gui', self.reaction(), BROWSER=base.NO_BROWSER.replace('--version', shlex.quote(self.at('browser.py').replace('\\', '/'))))
        self.opened()
        printed = page.url
        self.becomes(lambda: os.path.exists(note), True)
        with open(note, encoding='utf-8') as f:
            address = f.read()
        self.assertNotIn(re.search('t=(.*)', printed).group(1), address)
        page.goto(address)
        self.opened()
        self.assertEqual(page.url, printed)
        page.reload()
        self.opened()
        other = page.context.new_page()
        other.goto(address)
        self.assertEqual(other.inner_text('body'), 'Open the address that qm2paper printed in the terminal.')

    def test_in_the_preview_of_an_editor(self):
        """VS Code shows a page in such a frame, also one from another computer."""
        self.reaction()
        address = self.start().url
        page = self.page.context.new_page()
        page.set_content('<iframe sandbox="allow-scripts allow-forms allow-same-origin allow-downloads" style="width:95vw;height:95vh" src="%s"></iframe>' % address)
        inside = page.query_selector('iframe').content_frame()
        inside.click('.foot button', timeout=5000)
        self.becomes(lambda: inside.eval_on_selector_all('.row input', 'all => all.map(x => x.value)'), ['R', 'TS', 'P'])
        self.becomes(lambda: 'Computational methods' in inside.query_selector('#stage iframe').content_frame().inner_text('main'), True)
        with page.expect_download() as d:
            inside.click('#docx')
        self.assertTrue(zipfile.is_zipfile(d.value.path()))

    def test_files_from_this_computer(self):
        self.reaction()
        for name in ('notes.txt', '.hidden.log'):
            with open(self.at(name), 'w', encoding='utf-8') as f:
                f.write('nothing\n')
        other = self.at('elsewhere')
        os.makedirs(other)
        page = self.start(cwd=other)
        with page.expect_file_chooser() as chooser:
            page.click('#pickfolder')
        chooser.value.set_files(self.dir)
        self.opened()
        self.assertEqual(page.inner_text('#where'), os.path.basename(self.dir))
        page.reload()
        self.opened()
        self.assertEqual(page.inner_text('#where'), os.path.basename(self.dir))
        page.click('#again')
        self.becomes(lambda: page.input_value('aside form input').endswith('elsewhere'), True)
        with page.expect_file_chooser() as chooser:
            page.click('#pickfiles')
        self.assertTrue(chooser.value.is_multiple())
        chooser.value.set_files([self.at('R', 'opt.log'), self.at('notes.txt')])
        self.becomes(self.names, ['C4H2'])                                      # 'opt' says nothing
        page.click('#again')
        page.set_input_files('#filesinput', self.at('notes.txt'))
        self.becomes(lambda: page.inner_text('#wrong'), 'notes.txt holds no table: there are no columns with numbers.')
        with open(self.at('notes.pdf'), 'w', encoding='utf-8') as f:
            f.write('nothing\n')
        page.set_input_files('#filesinput', self.at('notes.pdf'))
        self.becomes(lambda: page.inner_text('#wrong').startswith('None of these files is a table or an output'), True)
        for text, wanted in (('{"energy": "G", "states": {"A": 0, "TS": 9, "B": 1}}', None), ('{"states": ', 'is not valid JSON')):
            with open(self.at('input.json'), 'w', encoding='utf-8') as f:
                f.write(text)
            page.set_input_files('#filesinput', self.at('input.json'))
            if wanted:
                self.becomes(lambda: wanted in page.inner_text('#wrong'), True)
            else:
                self.becomes(self.names, ['A', 'TS', 'B'])

    def test_dropped_files(self):
        self.reaction()
        page = self.start(cwd=self.at('P'))
        page.wait_for_selector('.foot button')
        drop = '''([name, text, where]) => { const d = new DataTransfer(); d.items.add(new File([text], name)); const f = document.querySelector(where), w = f ? f.contentWindow : window;
            for (const kind of ['dragover', 'drop']) w.dispatchEvent(new w.DragEvent(kind, {dataTransfer: d, bubbles: true, cancelable: true})) }'''
        page.evaluate(drop, ['first.log', self.read('R', 'opt.log'), 'none'])
        self.becomes(self.names, ['first'])
        self.paper().evaluate('scrollTo(0, 400)')
        page.evaluate(drop, ['second.log', self.read('TS', 'opt.log'), '#stage iframe'])         # onto the paper
        self.becomes(self.names, ['second'])
        self.assertEqual(self.paper().evaluate('scrollY'), 0)                   # another paper is read from the top
        self.paper().evaluate('scrollTo(0, 300)')
        page.evaluate(drop, ['third.pdf', 'nothing', '#stage iframe'])
        self.becomes(lambda: page.inner_text('#wrong').startswith('None of these files is a table or an output'), True)
        self.assertEqual((self.names(), self.paper().evaluate('scrollY')), (['second'], 300))
        self.assertFalse(page.evaluate('document.body.classList.contains("over")'))

    def test_a_dropped_folder(self):
        """A real one, with folders in it, as it comes from the desktop."""
        folder = self.reaction()
        page = self.start(cwd=self.at('P'))
        page.wait_for_selector('.foot button')
        try:
            hand = page.context.new_cdp_session(page)
        except Exception:
            self.skipTest('only Chrome and Edge take a folder from a test')

        def drop(path, x, y):
            for kind in ('dragEnter', 'dragOver', 'drop'):
                hand.send('Input.dispatchDragEvent', {'type': kind, 'x': x, 'y': y, 'data': {'items': [], 'files': [path], 'dragOperationsMask': 1}})
        drop(folder, 700, 450)
        self.opened()
        for k in range(130):                                    # a browser hands out a hundred files at a time
            gau(self.at('many', 'part%d' % (k // 120), 'c%03d.log' % k), -100 - k * 1e-3, '# opt b3lyp/6-31g(d)', atoms=chain(40 + k))
        drop(self.at('many'), 900, 500)                         # onto the paper
        self.becomes(lambda: len(self.names()) + self.text().count('same structure as'), 130)
        self.assertFalse(page.evaluate('document.body.classList.contains("over")'))

    def test_dragged_words(self):
        """Only files are for the window. A word that somebody drags must not leave the paper pale, and can go into a field."""
        page = self.start('--gui', self.reaction())
        self.opened()
        frame, word = page.query_selector('#stage iframe'), '''e => { const r = document.createRange(), n = document.querySelector(e).firstChild, s = getSelection(); r.setStart(n, 0); r.setEnd(n, 4);
            s.removeAllRanges(); s.addRange(r); const q = r.getBoundingClientRect(); return [q.left + q.width / 2, q.top + q.height / 2] }'''
        for source, to, want in ((self.paper(), (900, 600), ''), (self.paper(), (700, 30), ''), (page, (900, 600), ''), (page, (150, 190), 'Soft')):
            with self.subTest(to):
                x, y = source.evaluate(word, '.abstract b' if source != page else '.notes li')
                if source != page:
                    at = frame.bounding_box()
                    k = at['width'] / source.evaluate('innerWidth')
                    x, y = at['x'] + k * x, at['y'] + k * y
                page.mouse.move(x, y)
                page.mouse.down()
                page.wait_for_timeout(300)                      # a Mac takes hold of words only after a moment
                page.mouse.move(x + 5, y + 5, steps=3)
                page.mouse.move(*to, steps=8)
                page.wait_for_timeout(50)
                pale = [page.evaluate('document.body.classList.contains("over")')]
                page.mouse.up()
                page.wait_for_timeout(200)
                pale.append(page.evaluate('document.body.classList.contains("over")'))
                self.assertEqual((pale, page.input_value('[data-key=authors]').strip()), ([False, False], want))

    def test_the_last_state_stays(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        for left in (2, 1):
            page.locator('.row').first.hover()
            page.locator('.row button').first.click()
            self.becomes(lambda: len(self.names()), left)
        self.assertEqual((self.names(), page.locator('.row button').count()), (['P'], 0))
        self.says('P')
        page.reload()                                                           # and nothing is forgotten
        self.opened(['P'], ['0.0'])
        self.assertEqual([x.split('\n')[0] for x in page.locator('.item').all_inner_texts()], ['R', 'TS', 'R/broken.log'])
        self.assertEqual(page.inner_text('h2:has-text("Not used") span'), '3')
        self.put_back('TS', ['TS', 'P'])
        self.put_back('R', ['R', 'TS', 'P'])
        self.says('18.8')

    def test_a_wrong_file_leaves_the_paper_alone(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.fill('[data-key=title]', 'Work of an hour')
        self.says('Work of an hour')
        gau(self.at('stopped.log'), -1., end=False)
        with open(self.at('broken.json'), 'w', encoding='utf-8') as f:
            f.write('{"folder": "nowhere at all"}')
        with open(self.at('notes.txt'), 'w', encoding='utf-8') as f:
            f.write('nothing\n')
        for file, words in (('notes.txt', 'notes.txt holds no table'), ('stopped.log', 'No finished calculation found in outputs.'), ('broken.json', 'Folder not found')):
            page.set_input_files('#filesinput', self.at(file))
            self.becomes(lambda: words in page.inner_text('#wrong'), True)
            self.assertFalse(page.is_visible('#empty'))
            self.assertEqual(page.input_value('[data-key=title]'), 'Work of an hour')
            self.says('Work of an hour')
        page.locator('.row input').first.fill('Reactant')                       # and it can still be changed, kept and saved
        self.says('above Reactant')
        self.assertFalse(page.is_visible('#wrong'))
        name, data = self.saved('#docx')
        self.assertEqual(name, os.path.basename(self.dir) + '.docx')
        with zipfile.ZipFile(self.at('saved')) as z:
            self.assertIn('Work of an hour', z.read('word/document.xml').decode())
        page.reload()
        self.opened(('Reactant', 'TS', 'P'))
        self.says('Work of an hour')

    def test_a_start_that_fails_offers_the_folders(self):
        page = self.start('--gui', self.at())
        self.becomes(lambda: page.is_visible('#wrong') and page.is_visible('#empty') and page.is_visible('.foot button'), True)

    # ---- changes

    def test_names_and_order(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        name = page.locator('.row input').first
        name.fill('Reactant')
        self.says('above Reactant')
        self.assertEqual(page.evaluate('document.activeElement.value'), 'Reactant')
        self.assertEqual(self.names(), ['Reactant', 'TS', 'P'])
        self.assertEqual(self.values(), ['0.0', '18.8', '−6.3'])
        page.locator('.row input').nth(2).press('Alt+ArrowUp')
        self.becomes(self.names, ['Reactant', 'P', 'TS'])
        self.assertEqual(page.evaluate('document.activeElement.value'), 'P')
        page.locator('.row input').nth(1).press('Alt+ArrowDown')
        self.becomes(self.names, ['Reactant', 'TS', 'P'])
        page.locator('.row').nth(1).hover()
        page.locator('.row button').nth(1).click()
        self.becomes(self.names, ['Reactant', 'P'])
        self.becomes(lambda: [x.split('\n')[0] for x in page.locator('.item').all_inner_texts()][:1], ['TS'])
        page.click('text=Put back')
        self.becomes(self.names, ['Reactant', 'TS', 'P'])
        self.says('above Reactant')
        page.reload()
        self.opened(('Reactant', 'TS', 'P'))
        self.says('above Reactant')

    def drag(self, page, start, *stops):
        grip = None
        while not grip:                                                         # the panel may just be made again
            grip = page.locator('.grip').nth(start).bounding_box()
        x, y = grip['x'] + 8, grip['y'] + 16
        page.mouse.move(x, y)
        page.mouse.down()
        for dx, dy in stops:
            page.mouse.move(x + dx, y + dy, steps=8)
            page.wait_for_timeout(20)
        self.picture('held')
        page.mouse.up()

    def test_moving_with_the_keyboard_from_the_ends(self):
        page = self.start('--gui', self.lacking(), '--energy', 'E')
        self.opened(('R', 'TS1', 'IM', 'TS2', 'P'), ('0.0', '18.8', '6.3', '12.6', '−6.3'))
        for k, away, back, names in (4, 'Down', 'Up', ['R', 'TS1', 'IM', 'P', 'TS2']), (0, 'Up', 'Down', ['TS1', 'R', 'IM', 'P', 'TS2']):
            for way in (away, back):                                            # there is nothing beyond the end, and then it goes the other way
                page.locator('.row input').nth(k).press('Alt+Arrow' + way)
            self.becomes(self.names, names)
            self.paper()

    def test_dragging_a_row(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        self.drag(page, 0, (0, 64))
        self.becomes(self.names, ['TS', 'P', 'R'])
        self.assertEqual(page.locator('.row.moving').count(), 0)
        self.drag(page, 2, (0, -34), (0, -4))                                   # and back again before it is let go
        self.drag(page, 2, (0, -64))
        self.becomes(self.names, ['R', 'TS', 'P'])

    def test_dragging_while_the_paper_is_made_again(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.locator('.row input').first.fill('Reactant')
        self.drag(page, 0, *((0, k) for k in range(2, 66, 2)))                  # the new paper comes in the middle of this
        self.becomes(self.names, ['TS', 'P', 'Reactant'])
        self.says('Reactant')
        self.assertEqual(self.names(), ['TS', 'P', 'Reactant'])

    def test_a_row_let_go_over_the_paper(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        self.drag(page, 0, (0, 34), (700, 34))
        self.becomes(self.names, ['TS', 'R', 'P'])
        self.assertEqual(page.locator('.row.moving').count(), 0)

    def test_dragging_in_a_long_list(self):
        file = self.at('numbers.json')
        with open(file, 'w', encoding='utf-8') as f:
            json.dump({'energy': 'G', 'states': {'S%d' % k: k % 7 for k in range(40)}}, f)
        for size in ((1440, 900), (700, 600)):                                  # in the narrow window the whole page scrolls
            with self.subTest(size=size):
                page = self.start('--gui', file, size=size)
                self.becomes(lambda: len(self.names()), 40)
                self.paper()
                page.locator('.grip').nth(39).scroll_into_view_if_needed()
                grip, top = page.locator('.grip').nth(39).bounding_box(), page.locator('header').bounding_box()
                x = grip['x'] + 8
                page.mouse.move(x, grip['y'] + 16)
                page.mouse.down()
                page.evaluate('() => { window.tops = []; window.watch = setInterval(() => tops.push(side.scrollTop + scrollY), 8) }')
                page.mouse.move(x, max(0, top['y'] + top['height']) + 10, steps=10)                 # at the edge the list runs on
                self.becomes(lambda: self.names()[0], 'S39')
                page.mouse.up()
                self.assertEqual(page.evaluate('() => { clearInterval(watch); return tops.filter((y, k) => k && y > tops[k - 1]).length }'), 0)         # and never back
                self.says('S39')
                self.assertEqual(self.names()[:3], ['S39', 'S0', 'S1'])
                page.evaluate('() => { side.scrollTop = 0; scrollTo(0, 0) }')
                y = page.locator('.grip').nth(0).bounding_box()['y']
                page.mouse.move(x, y + 16)
                page.mouse.down()
                page.mouse.move(x, y + 48, steps=4)
                page.mouse.wheel(0, 96)
                page.wait_for_timeout(300)
                page.mouse.move(x, y + 49)
                page.mouse.up()
                self.becomes(lambda: self.names()[:6], ['S0', 'S1', 'S2', 'S3', 'S39', 'S4'])

    def test_a_row_held_at_the_edge(self):
        """The list runs on only while there is more of it."""
        for size in ((1440, 500), (700, 600)):
            with self.subTest(size=size):
                page = self.start('--gui', self.reaction(), size=size)
                self.opened()
                self.paper()
                at = lambda: page.evaluate('[side.scrollTop, scrollY]')
                grip, before = page.locator('.grip').nth(0).bounding_box(), at()
                self.assertLess(page.locator('.row').nth(2).bounding_box()['y'] + 32, size[1])
                page.mouse.move(grip['x'] + 8, grip['y'] + 8)
                page.mouse.down()
                page.mouse.move(grip['x'] + 8, size[1] - 5, steps=8)
                page.wait_for_timeout(500)
                self.assertEqual(at(), before)
                page.mouse.up()
                self.becomes(self.names, ['TS', 'P', 'R'])

    def test_choices(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.select_option('[data-key=unit0]', 'kJ/mol')
        self.becomes(self.values, ['0.0', '78.8', '−26.3'])
        self.says('78.8 kJ/mol')
        page.select_option('[data-key=unit0]', 'kcal/mol')
        self.says('18.8 kcal/mol')
        page.select_option('[data-key=ref0]', 'P')
        self.becomes(self.values, ['6.3', '25.1', '0.0'])
        page.select_option('[data-key=ref0]', 'R')
        self.becomes(self.values, ['0.0', '18.8', '−6.3'])
        for energy, words in (('E', 'electronic energy'), ('E0', 'zero-point'), ('H', 'nthalp'), ('G', 'Gibbs')):
            page.select_option('[data-key=energy0]', energy)
            self.becomes(lambda: page.input_value('[data-key=energy0]'), energy)
            self.says(words)
        levels = page.eval_on_selector_all('[data-key=level0] option', 'all => all.map(x => x.value)')
        self.assertEqual(len(levels), 2)
        page.select_option('[data-key=level0]', next(x for x in levels if 'M06' not in x))
        self.says('were calculated at the B3LYP')
        page.select_option('[data-key=level0]', next(x for x in levels if 'M06' in x))
        self.says('were calculated at the SMD(water)/M06-2X')
        page.check('.check input >> nth=0')
        self.says('quasi-rigid-rotor')
        self.assertEqual(self.values(), ['0.0', '18.5', '−6.3'])
        page.check('.check input >> nth=1')
        self.says('1 M')
        self.assertEqual(page.eval_on_selector_all('.check input', 'all => all.map(x => x.checked)'), [True, True])
        self.picture('panel')
        page.uncheck('.check input >> nth=0')
        self.assertNotIn('quasi-rigid-rotor', self.text())
        self.assertEqual(self.values(), ['0.0', '18.8', '−6.3'])
        page.select_option('.head select', 'conformers')
        self.becomes(lambda: page.locator('.row output:visible').count(), 6)
        self.says('population')

    def test_conformers_are_sorted_until_somebody_moves_one(self):
        for name, turn, E, dG in (('a', 180, -158., .1), ('b', 60, -158.002, .105), ('c', 100, -157.999, .095)):
            gau(self.at(name + '.log'), E, '# opt freq b3lyp/6-31g(d)', chain(turn), ZPE=.13, dH=.14, dG=dG, freqs=(50., 900.))
        page = self.start('--gui', self.dir)
        self.opened(('c', 'a', 'b'), ('0.00', '2.51', '4.39'))
        page.select_option('[data-key=energy0]', 'E')
        self.becomes(self.names, ['b', 'a', 'c'])
        self.paper()
        page.reload()
        self.becomes(self.names, ['b', 'a', 'c'])
        self.paper()
        page.locator('.row input').first.press('Alt+ArrowDown')
        self.becomes(self.names, ['a', 'b', 'c'])
        self.paper()
        page.select_option('[data-key=energy0]', 'G')
        self.becomes(self.values, ['2.51', '4.39', '0.00'])
        self.assertEqual(self.names(), ['a', 'b', 'c'])

    def test_temperatures(self):
        for name, E, turn, freqs in (('R', -158., 180, (50., 900.)), ('TS', -157.97, 120, (-600., 900.)), ('P', -158.01, 60, (60., 900.))):
            for T, dG in ((298.15, .1), (373.15, .1 + .01 * (name == 'TS'))):
                gau(self.at(name, 'freq_%d.log' % T), E, '# %s freq b3lyp/6-31g(d) temperature=%g' % ('opt=(ts,calcfc)' if name == 'TS' else 'opt', T), chain(turn),
                    ZPE=.13, dH=.14, dG=dG, freqs=freqs, T=T)
        page = self.start('--gui', self.dir)
        self.opened()
        self.assertEqual(page.eval_on_selector_all('[data-key=temperature0] option', 'all => all.map(x => x.textContent)'), ['298.15 K', '373.15 K'])
        page.select_option('[data-key=temperature0]', '373.15')
        self.becomes(self.values, ['0.0', '25.1', '−6.3'])
        self.says('373.15 K')

    def test_title_and_authors(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        title = page.locator('[data-key=title]')
        title.fill('')
        title.press_sequentially('Rotation of butane', delay=60)                # the paper is made again while this is typed
        self.becomes(lambda: self.text('h1 >> nth=0'), 'Rotation of butane')
        self.assertEqual(page.evaluate('[document.activeElement.value, document.activeElement.selectionStart]'), ['Rotation of butane', 18])
        title.evaluate('e => e.setSelectionRange(0, 0)')
        title.press_sequentially('Slow ', delay=150)
        self.becomes(lambda: self.text('h1 >> nth=0'), 'Slow Rotation of butane')
        page.fill('[data-key=authors]', 'A. Author, B. Writer')
        page.fill('[data-key=affiliation]', 'Somewhere')
        self.becomes(lambda: (self.text('.authors'), self.text('.affiliation')), ('A. Author, B. Writer', 'Somewhere'))
        self.assertEqual(page.title(), '%s · QM2Paper' % os.path.basename(self.dir))

    def test_the_texts(self):
        """They are folded away until somebody writes, and stay open while the paper is made again."""
        page = self.start('--gui', self.reaction())
        self.opened()
        self.assertFalse(page.is_visible('[data-key=introduction]'))
        page.click('summary')
        first = page.locator('[data-key=introduction]')
        first.click()
        page.keyboard.type('One reason.')
        self.says('Introduction One reason.')
        page.keyboard.press('Enter')
        page.keyboard.press('Enter')
        page.keyboard.type('Another reason.')
        self.becomes(lambda: self.paper().eval_on_selector_all('p', 'all => all.map(x => x.textContent).filter(x => /reason/.test(x))'), ['One reason.', 'Another reason.'])
        self.assertEqual(page.evaluate('[document.activeElement.dataset.key, document.activeElement.value]'), ['introduction', 'One reason.\n\nAnother reason.'])
        for key, words in (('abstract', 'What was found.'), ('methods', 'How it was done.'), ('discussion', 'What it means.'), ('conclusion', 'What remains.'), ('acknowledgments', 'Thanks.')):
            page.fill('[data-key=%s]' % key, words)
        text = self.text()
        found = [text.find(x) for x in ('What was found.', 'One reason.', 'How it was done.', 'above R', 'What it means.', 'Conclusion What remains.', 'Acknowledgments Thanks.')]
        self.assertEqual((min(found) >= 0, found), (True, sorted(found)), text)
        with zipfile.ZipFile(io.BytesIO(self.saved('#zip')[1])) as z:                # and they go along
            given = json.loads(z.read(next(x for x in z.namelist() if x.endswith('paper.json'))))
        self.assertEqual((given['introduction'], given['acknowledgments']), ('One reason.\n\nAnother reason.', 'Thanks.'))
        page.fill('[data-key=abstract]', '')
        page.fill('[data-key=introduction]', '')
        self.becomes(lambda: [x in self.text() for x in ('What was found.', 'Introduction', 'Three stationary points were calculated')], [False, False, True])
        self.assertTrue(page.is_visible('[data-key=discussion]'))
        page.click('summary')
        page.fill('[data-key=title]', 'Changed')
        self.says('Changed')
        self.assertFalse(page.is_visible('[data-key=discussion]'))

    def test_korean(self):
        """A syllable is composed key by key. A field that is exchanged in between would break it."""
        page = self.start('--gui', self.reaction())
        self.opened()
        for field in ('[data-key=title]', '.row input >> nth=1'):
            page.eval_on_selector(field, '''e => { e.focus(); e.same = true; e.dispatchEvent(new CompositionEvent('compositionstart', {bubbles: true}));
                e.value = '하'; e.dispatchEvent(new InputEvent('input', {bubbles: true, isComposing: true})) }''')
            self.says('하')
            self.assertEqual(page.evaluate('[document.activeElement.same, document.activeElement.value]'), [True, '하'])
            page.evaluate('''() => { const e = document.activeElement; e.value = '한'; e.dispatchEvent(new InputEvent('input', {bubbles: true, isComposing: true}));
                e.dispatchEvent(new CompositionEvent('compositionend', {bubbles: true})) }''')
            self.says('한')
            self.assertEqual(page.evaluate('document.activeElement.value'), '한')
        field = '.row input >> nth=0'
        self.assertEqual(self.names(), ['R', '한', 'P'])
        self.becomes(lambda: page.eval_on_selector_all('[data-key=ref0] option', 'all => all.map(x => x.value)'), ['R', '한', 'P'])
        if self.engine not in ('firefox', 'webkit'):            # as a real keyboard does it
            keys = page.context.new_cdp_session(page)
            for field in ('[data-key=authors]', '.row input >> nth=0'):
                page.click(field)
                page.keyboard.press('ControlOrMeta+a')
                for word in ('ㅎ하한', 'ㄱ그글'):
                    for x in word:
                        keys.send('Input.imeSetComposition', {'text': x, 'selectionStart': 1, 'selectionEnd': 1})
                        page.wait_for_timeout(600)
                    keys.send('Input.insertText', {'text': x})
                self.says('한글')
                self.assertEqual(page.input_value(field), '한글')

        page.eval_on_selector(field, '''e => { e.focus(); e.dispatchEvent(new KeyboardEvent('keydown', {key: 'Enter', keyCode: 229, isComposing: true, bubbles: true, cancelable: true})) }''')
        self.assertEqual(page.evaluate('document.activeElement === document.querySelector(".row input")'), True)        # that Enter only ends the word
        page.keyboard.press('Enter')
        self.assertEqual(page.evaluate('document.activeElement === document.body'), True)

    def test_undo(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        plain = page.context.new_page()
        plain.set_content('<input>')
        plain.click('input')
        plain.keyboard.type('x')
        plain.keyboard.press('ControlOrMeta+z')
        if plain.input_value('input'):
            self.skipTest('this browser has no undo')                           # the engine of Safari on Linux
        plain.close()
        page.click('[data-key=title]')
        page.keyboard.press('End')
        page.keyboard.type(' again')
        self.becomes(lambda: self.text('h1 >> nth=0').endswith(' again'), True)
        page.keyboard.press('ControlOrMeta+z')
        self.becomes(lambda: self.text('h1 >> nth=0').endswith('again'), False)
        page.click('.row input >> nth=1')
        page.keyboard.press('End')
        page.keyboard.type('x')
        self.says('TSx')
        page.keyboard.press('ControlOrMeta+z')
        self.becomes(self.names, ['R', 'TS', 'P'])
        self.becomes(lambda: 'TSx' in self.text(), False)

    def test_a_field_that_is_left(self):
        """A field is left alone while somebody is in it. Afterwards it says what the paper says."""
        page = self.start('--gui', self.reaction())
        self.opened()
        for field, before in (('[data-key=title]', 'Gibbs energy profile of C₄H₂'), ('.row input >> nth=1', 'TS')):
            self.assertEqual(page.input_value(field), before)
            page.click(field)
            page.keyboard.press('ControlOrMeta+a')
            page.keyboard.press('Backspace')
            page.wait_for_timeout(500)
            self.paper()
            self.assertEqual(page.input_value(field), '')
            page.keyboard.press('Tab')
            self.becomes(lambda: page.input_value(field), before)
        self.assertEqual(self.text('h1 >> nth=0'), 'Gibbs energy profile of C4H2')
        self.assertEqual(self.names(), ['R', 'TS', 'P'])

    def test_two_with_the_same_name(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.fill('[data-key=title]', 'Work of an hour')
        self.says('Work of an hour')
        page.locator('.row input').first.fill('TS')
        self.becomes(lambda: page.inner_text('#wrong'), 'Two states are called "TS".')
        self.assertEqual(self.names(), ['TS', 'TS', 'P'])
        page.reload()                                                           # nothing but the name that cannot be is gone
        self.opened()
        self.says('Work of an hour')
        self.assertEqual(page.input_value('[data-key=title]'), 'Work of an hour')
        page.locator('.row input').first.fill('TS')
        self.becomes(lambda: page.inner_text('#wrong'), 'Two states are called "TS".')
        page.locator('.row input').first.fill('TS 1')
        self.says('above TS 1')
        self.assertFalse(page.is_visible('#wrong'))

    def test_a_press_while_the_paper_is_made_again(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.locator('.row').nth(1).hover()
        a = page.locator('.row button').nth(1).bounding_box()
        page.locator('.row input').first.fill('Reactant')
        page.mouse.move(a['x'] + a['width'] / 2, a['y'] + a['height'] / 2)
        page.mouse.down()
        self.says('above Reactant')                                             # the new paper comes while the button is held
        page.mouse.up()
        self.becomes(self.names, ['Reactant', 'P'])

    def test_leaving_out_the_reference(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.select_option('[data-key=ref0]', 'P')
        self.becomes(self.values, ['6.3', '25.1', '0.0'])
        self.paper()
        page.locator('.row').nth(2).hover()
        page.locator('.row button').nth(2).click()
        self.becomes(self.names, ['R', 'TS'])
        self.assertEqual((self.values(), page.is_visible('#wrong')), (['0.0', '18.8'], False))
        self.put_back('P', ['R', 'TS', 'P'])
        self.becomes(self.values, ['6.3', '25.1', '0.0'])                       # and everything counts from it again

    def test_a_reference_by_the_name_it_had(self):
        """Until the paper is made again, the list has the old names."""
        page = self.start('--gui', self.reaction())
        self.opened()

        def slow(route):
            time.sleep(1)
            route.continue_()
        page.route('**/api/paper', slow)
        page.locator('.row input').nth(1).fill('Saddle')
        page.select_option('[data-key=ref0]', 'TS')
        self.becomes(self.values, ['−18.8', '0.0', '−25.1'])
        self.paper()
        self.assertEqual((self.names(), page.input_value('[data-key=ref0]'), page.is_visible('#wrong')), (['R', 'Saddle', 'P'], 'Saddle', False))

    def test_a_choice_that_cannot_be(self):
        folder = self.reaction()
        gau(self.at('TS', 'other.log'), -158.4, '# wb97xd/def2tzvp', chain(120))
        page = self.start('--gui', folder)
        self.opened()
        page.select_option('[data-key=ref0]', 'P')
        self.becomes(self.values, ['6.3', '25.1', '0.0'])
        self.paper()
        now, other = page.input_value('[data-key=level0]'), 'ωB97X-D/def2-TZVP'
        page.select_option('[data-key=level0]', other)                          # which P does not have
        self.becomes(lambda: page.is_visible('#wrong') and page.inner_text('#wrong'), 'The reference "P" is not one of the states: TS')
        self.becomes(lambda: page.input_value('[data-key=level0]'), now)
        self.assertEqual((self.names(), self.values()), (['R', 'TS', 'P'], ['6.3', '25.1', '0.0']))
        page.select_option('[data-key=unit0]', 'kJ/mol')                        # and it goes on from there
        self.becomes(self.values, ['26.3', '105.0', '0.0'])
        self.assertFalse(page.is_visible('#wrong'))
        self.assertEqual(self.saved('#docx')[0], os.path.basename(folder) + '.docx')

    def test_the_name_of_a_state_that_was_left_out(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        self.leave_out(0, ['TS', 'P'])
        self.paper()
        page.locator('.row input').nth(1).fill('R')
        self.says('of R is 25.1 kcal/mol below that of TS')
        self.paper()
        page.click('text=Put back')
        self.becomes(lambda: page.is_visible('#wrong') and page.inner_text('#wrong'), 'Two states are called "R".')
        self.becomes(lambda: page.locator('.item b').first.inner_text(), 'R')
        self.assertEqual((self.names(), self.values()), (['TS', 'R'], ['0.0', '−25.1']))
        page.locator('.row input').nth(1).fill('Product')
        self.says('of Product is 25.1 kcal/mol below that of TS')
        self.assertFalse(page.is_visible('#wrong'))
        self.put_back('R', ['R', 'TS', 'Product'])

    def leave_out(self, k, names):
        self.paper()
        self.page.locator('.row').nth(k).hover()
        self.page.locator('.row button').nth(k).click()
        self.becomes(self.names, names)

    def put_back(self, label, names):
        self.paper()
        self.page.locator('.item:has(b:text-is("%s")) button' % label).click()
        self.becomes(self.names, names)

    def test_what_lacks_something_comes_back(self):
        """A state without frequencies is no part of a Gibbs energy profile, but it is there for the electronic energy."""
        page = self.start('--gui', self.lacking())
        self.opened(('R', 'TS1', 'TS2', 'P'), ('0.0', '18.8', '12.6', '−6.3'))
        self.assertIn('no Gibbs energy (no frequency job)', page.inner_text('aside'))
        page.select_option('[data-key=energy0]', 'E')
        self.becomes(self.names, ['R', 'TS1', 'IM', 'TS2', 'P'])
        self.assertEqual((self.values(), page.locator('.item').count()), (['0.0', '18.8', '6.3', '12.6', '−6.3'], 0))
        self.says('IM')
        page.select_option('[data-key=energy0]', 'G')
        self.becomes(self.names, ['R', 'TS1', 'TS2', 'P'])
        self.paper()
        page.locator('.row input').nth(2).press('Alt+ArrowUp')
        self.becomes(self.names, ['R', 'TS2', 'TS1', 'P'])
        self.leave_out(3, ['R', 'TS2', 'TS1'])
        self.leave_out(0, ['TS2', 'TS1'])
        self.put_back('R', ['R', 'TS2', 'TS1'])
        self.put_back('P', ['R', 'TS2', 'TS1', 'P'])
        self.paper()
        page.select_option('[data-key=energy0]', 'E')
        self.becomes(self.names, ['R', 'TS2', 'TS1', 'IM', 'P'])                # still after the one it followed

    def test_rows_that_come_and_go_while_somebody_is_at_one(self):
        """The answer to a choice may take a while, and the next row is taken up in the meantime."""
        page = self.start('--gui', self.lacking())
        self.opened(('R', 'TS1', 'TS2', 'P'), ('0.0', '18.8', '12.6', '−6.3'))
        choose = '''([energy, k]) => { const s = document.querySelector('[data-key=energy0]'), e = document.querySelectorAll('.row input')[k];
                                       s.value = energy; s.dispatchEvent(new Event('change', {bubbles: true})); e.focus(); e.setSelectionRange(3, 3) }'''
        page.evaluate(choose, ['E', 2])
        self.becomes(self.names, ['R', 'TS1', 'IM', 'TS2', 'P'])
        page.keyboard.type('b')
        self.says('TS2b')
        self.assertEqual(self.names(), ['R', 'TS1', 'IM', 'TS2b', 'P'])
        page.evaluate(choose, ['G', 3])
        self.becomes(self.names, ['R', 'TS1', 'TS2b', 'P'])
        page.keyboard.type('c')
        self.becomes(self.names, ['R', 'TS1', 'TS2cb', 'P'])
        self.paper()
        page.locator('.row').nth(2).hover()
        a = page.locator('.row button').nth(2).bounding_box()
        page.mouse.move(a['x'] + a['width'] / 2, a['y'] + a['height'] / 2)
        page.evaluate(choose, ['E', 0])
        page.mouse.down()
        self.becomes(self.names, ['R', 'TS1', 'IM', 'TS2cb', 'P'])
        page.mouse.up()                                                         # the button that was pressed is not under the pointer any more
        page.wait_for_timeout(500)
        self.paper()
        self.assertEqual(self.names(), ['R', 'TS1', 'IM', 'TS2cb', 'P'])

    def test_molecules_that_two_states_share(self):
        file = self.at('sums.json')
        with open(file, 'w', encoding='utf-8') as f:
            json.dump({'energy': 'E', 'numbers_in': 'hartree', 'states': [{'label': 'A', 'E': -1}, {'label': 'B', 'E': -2}, {'label': 'A + B', 'sum': ['A', 'B']}, {'label': 'TS', 'E': -2.97}, {'label': 'C', 'E': -2.01}, {'label': 'A + C', 'sum': ['A', 'C']}]}, f)
        page = self.start('--gui', file)
        self.opened(('A + B', 'TS', 'A + C'), ('0.0', '18.8', '−6.3'))
        self.leave_out(0, ['TS', 'A + C'])                                      # A is still needed
        self.assertFalse(page.is_visible('#wrong'))
        self.leave_out(1, ['TS'])
        self.assertEqual(page.locator('.item b').all_inner_texts(), ['A + B', 'A + C'])
        self.put_back('A + C', ['TS', 'A + C'])
        self.leave_out(1, ['TS'])
        self.put_back('A + B', ['A + B', 'TS'])                                 # and now the other one brings it back
        self.put_back('A + C', ['A + B', 'TS', 'A + C'])
        self.becomes(self.values, ['0.0', '18.8', '−6.3'])
        self.leave_out(2, ['A + B', 'TS'])
        self.paper()
        page.locator('.row input').first.press('Alt+ArrowDown')                 # A goes with its sum, and the one that waits needs it too
        self.becomes(self.names, ['TS', 'A + B'])
        self.put_back('A + C', ['TS', 'A + C', 'A + B'])
        self.becomes(self.values, ['0.0', '−25.1', '−18.8'])

    def test_two_sets(self):
        for folder, high in (('gas', -157.97), ('water', -157.98)):
            for name, E, turn, freqs in (('R', -158., 180, (50., 900.)), ('TS', high, 120, (-600., 900.)), ('P', -158.01, 60, (60., 900.))):
                gau(self.at(folder, name + '.log'), E, '# opt%s freq b3lyp/6-31g(d)' % ('=(ts,calcfc)' if name == 'TS' else ''), chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=freqs)
        page = self.start('--gui', self.dir)
        self.opened(('R', 'TS', 'P') * 2, ('0.0', '18.8', '−6.3', '0.0', '12.6', '−6.3'))
        self.leave_out(4, ['R', 'TS', 'P', 'R', 'P'])
        self.paper()
        page.fill('[data-key=set0]', 'In gas')
        page.fill('[data-key=set1]', 'In water')
        self.says('In water')
        self.put_back('In water, TS', ['R', 'TS', 'P'] * 2)
        self.assertEqual(page.eval_on_selector_all('[data-key^=set]', 'all => all.map(x => x.value)'), ['In gas', 'In water'])
        page.select_option('[data-key=unit1]', 'kJ/mol')
        self.becomes(self.values, ['0.0', '18.8', '−6.3', '0.0', '52.5', '−26.3'])
        page.select_option('[data-key=ref1]', 'P')
        self.becomes(self.values, ['0.0', '18.8', '−6.3', '26.3', '78.8', '0.0'])
        for first, name in (3, 'In water'), (0, 'In gas'):                         # a set without rows is gone, and comes back with them where it was
            for left in ['TS', 'P'], ['P'], []:
                self.leave_out(first, ['R', 'TS', 'P'] + left if first else left + ['R', 'TS', 'P'])
            for label, back in ('P', ['P']), ('R', ['R', 'P']), ('TS', ['R', 'TS', 'P']):
                self.put_back(name + ', ' + label, ['R', 'TS', 'P'] + back if first else back + ['R', 'TS', 'P'])
            self.becomes(self.values, ['0.0', '18.8', '−6.3', '26.3', '78.8', '0.0'])
        self.says('In water')

    # ---- figures from tables

    def test_what_a_table_is_drawn_like(self):
        self.write('kin.csv', self.KIN)
        self.write('pmf.csv', self.PMF)
        page = self.start('--gui', self.dir)
        self.becomes(self.figures, ['kcat and Km by variant', 'PMF against CV'])
        self.becomes(self.names, ['kcat (s⁻¹)', 'Km (mM)', 'PMF (kcal/mol)'])
        self.picture('two')
        page.fill('[data-key=figure1]', 'The barrier')
        self.says('Figure 2. The barrier')
        self.assertEqual(page.evaluate('document.activeElement.value'), 'The barrier')
        name = page.locator('.row input').nth(2)
        name.fill('Free energy')
        self.says('Figure 2 shows free energy against CV')
        self.assertEqual(page.evaluate('document.activeElement.value'), 'Free energy')
        name.press('Enter')
        self.becomes(self.names, ['kcat (s⁻¹)', 'Km (mM)', 'Free energy (kcal/mol)'])          # the unit is still that of the column
        page.fill('[data-key=xname1]', 'ξ (nm)')
        self.says('free energy against ξ for three values from 1 to 3 nm')
        self.assertEqual(page.eval_on_selector_all('[data-key=kind0] option', 'all => all.map(x => x.textContent)'), ['Values', 'Table'])
        page.select_option('[data-key=kind1]', 'bars')
        self.says('Figure 2 and Table 2 show free energy by ξ')
        page.select_option('[data-key=kind1]', 'line')
        self.says('free energy against ξ for three values from 1 to 3 nm')
        page.select_option('[data-key=x0]', label='Km (mM)')                    # numbers against numbers are another kind of figure
        self.becomes(self.names, ['kcat (s⁻¹)', 'Free energy (kcal/mol)'])
        self.becomes(self.figures, ['kcat against Km', 'The barrier'])          # the name that was found goes with it
        self.says('Figure 1 shows kcat against Km')
        page.select_option('[data-key=x0]', label='kcat (s⁻¹)')                 # the two change places
        self.becomes(self.names, ['Km (mM)', 'Free energy (kcal/mol)'])
        self.says('Figure 1 shows Km against kcat')
        page.select_option('[data-key=x0]', label='Variant')
        self.says('Figure 1 and Table 1 show Km by variant')
        page.select_option('[data-key=add0]', label='kcat (s⁻¹)')
        self.becomes(self.names, ['Km (mM)', 'kcat (s⁻¹)', 'Free energy (kcal/mol)'])
        self.says('12.3 ± 0.4')                                 # with its error
        page.locator('.row input').first.press('Alt+ArrowDown')
        self.becomes(self.names, ['kcat (s⁻¹)', 'Km (mM)', 'Free energy (kcal/mol)'])
        self.says('kcat and Km by variant')
        self.picture('changed')
        page.reload()
        self.becomes(self.figures, ['kcat and Km by variant', 'The barrier'])
        self.becomes(self.names, ['kcat (s⁻¹)', 'Km (mM)', 'Free energy (kcal/mol)'])

    def test_a_map(self):
        self.write('fes.csv', base.Maps.surface(self, base.Maps.WELLS, base.Maps.X, base.Maps.Y))
        page = self.start('--gui', self.dir)
        self.becomes(self.figures, ['PMF over CV1 and CV2'])
        self.becomes(self.names, ['PMF (kcal/mol)'])
        self.says('The lowest minimum, A, lies at CV1 = −1.0 Å and CV2 = −0.5 Å.')
        self.assertEqual(page.eval_on_selector_all('[data-key=kind0] option', 'all => all.map(x => x.textContent)'), ['Curve', 'Points', 'Map', 'Values', 'Table'])
        self.picture('map')
        page.select_option('[data-key=x0]', label='CV2 (Å)')                    # the axes change places
        self.becomes(self.figures, ['PMF over CV2 and CV1'])
        self.says('The lowest minimum, A, lies at CV2 = −0.5 Å and CV1 = −1.0 Å.')
        page.fill('[data-key=overname0]', 'ψ (nm)')
        self.says('Figure 1 shows PMF over CV2 and ψ for 825 values, from −1.2 to 1.2 Å and from −1.6 to 1.6 nm.')
        page.select_option('[data-key=kind0]', 'points')
        self.becomes(self.figures, ['PMF against CV2'])
        self.assertEqual(page.locator('[data-key=overname0]').count(), 0)
        page.select_option('[data-key=add0]', label='CV1 (Å)')
        self.becomes(self.names, ['PMF (kcal/mol)', 'CV1 (Å)'])
        page.select_option('[data-key=kind0]', 'map')
        self.becomes(self.figures, ['PMF over CV1 and CV2'])
        self.becomes(self.names, ['PMF (kcal/mol)'])
        page.reload()
        self.becomes(self.figures, ['PMF over CV1 and CV2'])

    def test_two_maps_with_one_scale(self):
        for name, more in (('wt', 0), ('k45a', 3)):
            self.write(name + '.csv', base.Maps.surface(self, lambda x, y: base.Maps.WELLS(x, y) + more * x, base.Maps.X, base.Maps.Y))
        page = self.start('--gui', self.dir)
        self.becomes(self.names, ['k45a', 'wt'])
        page.locator('.row input').first.fill('K45A')
        self.says('For K45A, the lowest minimum, A, lies at')
        page.fill('[data-key=axis0]', 'Free energy (kcal/mol)')
        self.drawn('Free energy (kcal/mol)')
        self.picture('maps')
        page.locator('.row button').first.click()
        self.becomes(self.names, ['PMF (kcal/mol)'])                              # one file: its columns

    def test_a_figure_that_is_left_out(self):
        self.write('kin.csv', self.KIN)
        self.write('pmf.csv', self.PMF)
        page = self.start('--gui', self.dir)
        self.becomes(self.figures, ['kcat and Km by variant', 'PMF against CV'])
        self.paper()
        page.locator('section:has([data-key=figure0]) .head button').click()
        self.becomes(self.figures, ['PMF against CV'])
        self.assertNotIn('Variant', self.text())
        page.reload()
        self.becomes(self.figures, ['PMF against CV'])
        self.paper()
        page.click('.item:has(b:text-is("kcat and Km by variant")) button')
        self.becomes(self.figures, ['kcat and Km by variant', 'PMF against CV'])
        self.says('Figure 1 and Table 1 show kcat and Km by variant')
        self.leave_out(1, ['kcat (s⁻¹)', 'PMF (kcal/mol)'])
        self.becomes(lambda: page.locator('.row button').count(), 0)            # the last column stays
        self.assertEqual(page.eval_on_selector_all('[data-key=add0] option', 'all => all.map(x => x.textContent)'), ['Choose', 'kcat err', 'Km (mM)'])

    def test_curves_of_several_files(self):
        for name, top in (('WT', '18.0'), ('K45A', '21.5')):
            self.write('pmf_%s.csv' % name, self.PMF.replace('18.0', top))
        page = self.start('--gui', self.dir)
        self.becomes(self.figures, ['PMF against CV'])
        self.becomes(self.names, ['K45A', 'WT'])
        page.locator('.row input').first.press('Alt+ArrowDown')
        self.becomes(self.names, ['WT', 'K45A'])
        self.says('For WT, the maximum at 2 Å lies 18.0 kcal/mol')
        page.locator('.row input').first.fill('wild type')
        self.drawn('wild type')
        self.assertEqual(page.evaluate('document.activeElement.value'), 'wild type')
        page.fill('[data-key=axis0]', 'Free energy')
        self.drawn('Free energy (kcal/mol)')
        self.picture('several')
        self.leave_out(1, ['PMF (kcal/mol)'])
        self.assertEqual(page.locator('.item').all_inner_texts(), ['pmf_K45A.csv\nAdd\na table'])
        page.select_option('[data-key=add0]', label='pmf_K45A.csv')
        self.becomes(self.names, ['WT', 'K45A'])
        self.becomes(lambda: page.locator('.item').count(), 0)

    def test_tables_that_wait_next_to_outputs(self):
        self.reaction()
        self.write('pmf.csv', self.PMF)
        page = self.start('--gui', self.dir)
        self.opened()
        page.click('.item:has(b:text-is("pmf.csv")) button')
        self.becomes(self.figures, ['PMF against CV'])
        self.becomes(self.names, ['R', 'TS', 'P', 'PMF (kcal/mol)'])
        self.says('PMF against CV')
        self.leave_out(1, ['R', 'P', 'PMF (kcal/mol)'])
        self.put_back('TS', ['R', 'TS', 'P', 'PMF (kcal/mol)'])

    def test_tables_from_this_computer(self):
        self.write('pmf.csv', self.PMF)
        self.write('kin.csv', self.KIN)
        self.write('book.xls', 'PK')
        self.write('all/a.csv', self.PMF)
        self.write('all/b.dat', '1 2\n2 3\n')
        gau(self.at('R.log'), -158., '# opt b3lyp/6-31g(d)', chain(180))
        page = self.start(cwd=self.at('all'))
        page.set_input_files('#filesinput', [self.at('pmf.csv'), self.at('kin.csv')])
        self.becomes(self.figures, ['kcat and Km by variant', 'PMF against CV'])
        self.assertEqual(page.inner_text('#where'), 'tables')
        name, data = self.saved('#docx')
        self.assertEqual(name, 'tables.docx')
        page.set_input_files('#filesinput', [self.at('pmf.csv'), self.at('R.log')])              # both were asked for
        self.becomes(lambda: (self.figures(), self.names()), (['PMF against CV'], ['R', 'PMF (kcal/mol)']))
        page.set_input_files('#filesinput', self.at('pmf.csv'))
        self.becomes(lambda: page.inner_text('#where'), 'pmf')
        page.set_input_files('#filesinput', self.at('book.xls'))
        self.becomes(lambda: page.inner_text('#wrong'), 'book.xls is a workbook. Save the sheet as CSV first, or copy its cells and paste them here.')
        with zipfile.ZipFile(self.at('book.xlsx'), 'w') as z:
            for part, text in base.Workbooks.BOOK.items():
                z.writestr(part, text.replace('State', 'Variant'))
        page.set_input_files('#filesinput', self.at('book.xlsx'))
        self.becomes(lambda: (page.inner_text('#where'), self.figures(), page.inner_text('#wrong')), ('book', ['ΔG and yield by variant'], ''))
        self.assertIn('55.5', self.paper().inner_text('body'))
        with page.expect_file_chooser() as chooser:
            page.evaluate('document.getElementById("folderinput").click()')
        chooser.value.set_files(self.at('all'))
        self.becomes(lambda: (page.inner_text('#where'), self.figures()), ('all', ['PMF against CV']))

    def test_several_tables_in_one_file(self):
        """Every curve is a figure, and the lists around them can be added."""
        self.write('pmf.txt', base.Tables.REPORT)
        page = self.start(cwd=self.dir)
        page.set_input_files('#filesinput', self.at('pmf.txt'))
        self.becomes(self.figures, ['s1 PMF', 's2 PMF'])
        page.click('li:has-text("pmf.txt#16") >> text=Add')
        self.becomes(self.figures, ['s1 PMF', 's2 PMF', 'target, <xi>, and C-H by s2 window'])
        self.assertIn('pmf.txt#4', page.inner_text('aside'))
        self.says('s2 PMF')
        page.click('[aria-label="Leave out s1 PMF"]')
        self.becomes(self.figures, ['s2 PMF', 'target, <xi>, and C-H by s2 window'])
        page.click('li:has-text("s1 PMF") >> text=Put back')
        self.becomes(self.figures, ['s1 PMF', 's2 PMF', 'target, <xi>, and C-H by s2 window'])

    def test_pasted_cells(self):
        """Copied in a spreadsheet, pasted with the keys: nothing needs to be saved as a file."""
        page = self.start(cwd=self.dir)
        page.wait_for_selector('.foot button')

        def paste(text, where):
            page.evaluate("t => { const a = document.createElement('textarea'); a.id = 'cells'; document.body.append(a); a.value = t; a.select() }", text)
            page.keyboard.press('ControlOrMeta+c')
            page.evaluate("document.getElementById('cells').remove()")
            where.evaluate("() => { focus(); window.given = false; addEventListener('paste', () => { window.given = true }) }")
            page.keyboard.press('ControlOrMeta+v')
            if self.engine == 'webkit' and not where.evaluate('given'):          # WebKit 18 for Linux has no such key outside a field
                where.evaluate("t => { const d = new DataTransfer(); d.setData('text/plain', t); document.body.dispatchEvent(new ClipboardEvent('paste', {clipboardData: d, bubbles: true, cancelable: true})) }", text)
        paste(self.PMF.replace(',', '\t'), page)
        self.becomes(self.figures, ['PMF against CV'])
        self.says('The maximum at 2 Å lies 18.0 kcal/mol')
        self.assertEqual(page.inner_text('#where'), 'table')
        paste(self.KIN.replace(',', '\t'), self.paper())        # the keys go to the paper after a click on it
        self.becomes(self.figures, ['kcat and Km by variant'])
        paste('only words', page)
        paste('12.5', page)
        page.focus('[data-key=authors]')
        page.keyboard.press('ControlOrMeta+v')
        self.becomes(lambda: page.input_value('[data-key=authors]'), '12.5')
        self.assertEqual((self.figures(), page.is_visible('#wrong')), (['kcat and Km by variant'], False))
        asks = "e => (e || document.body).dispatchEvent(new Event('beforepaste', {bubbles: true, cancelable: true}))"
        self.assertEqual([page.evaluate(asks), self.paper().evaluate(asks), page.eval_on_selector('[data-key=authors]', asks)], [False, False, True])          # Safari offers "Paste" outside a field if the page says so

    # ---- the paper

    def place(self, element):
        """Left, top, right and bottom of an element of the paper in the window, which shows the paper at some scale."""
        a = element.evaluate('e => { const r = e.getBoundingClientRect(); return [r.left, r.top, r.right, r.bottom] }')
        x, y, k = self.page.evaluate('() => { const f = document.querySelector("#stage iframe"), r = f.getBoundingClientRect(); return [r.left, r.top, r.width / f.contentWindow.innerWidth] }')
        return [a[0] * k + x, a[1] * k + y, a[2] * k + x, a[3] * k + y]

    def test_where_a_number_comes_from(self):
        for size in ((1440, 900), (1000, 700), (1900, 1000)):                   # the paper is shown at another scale in each
            with self.subTest(size=size):
                page = self.start('--gui', self.reaction(), size=size)
                self.opened()
                paper = self.paper()
                box, numbers = paper.query_selector('#from'), [x for x in paper.query_selector_all('main [data-k]') if x.is_visible()]

                def point(x, where='center'):
                    page.mouse.move(340, 60)                                    # off the numbers, or the box of the last one may lie over this one
                    x.evaluate('(e, where) => e.scrollIntoView({block: where})', where)
                    self.becomes(box.is_visible, False)
                    a = self.place(x)
                    page.mouse.move((a[0] + a[2]) / 2, (a[1] + a[3]) / 2)
                    return a

                self.assertFalse(box.is_visible())
                for k, x in enumerate(numbers[::max(1, len(numbers) // 15)] + numbers[-2:]):
                    a, said = point(x, ('center', 'end', 'start')[k % 3]), x.text_content()
                    self.assertTrue(box.is_visible(), said)
                    b = self.place(box)
                    self.assertTrue(b[0] >= 336 and b[1] >= 56 and b[2] <= size[0] and b[3] <= size[1], (said, a, b))       # all of it can be seen
                    self.assertLess(max(b[1] - a[3], a[1] - b[3]), 30, (said, a, b))                                        # right below or above the number
                    self.assertLess(max(b[0] - a[2], a[0] - b[2]), 30, (said, a, b))
                a = point(next(x for x in numbers if x.text_content() == '18.8'))
                page.mouse.down()
                page.mouse.up()
                self.picture('%d' % size[0])
                said = box.inner_text()
                self.assertIn('TS/sp.log', said)
                self.assertIn('SCF Done:', said)
                page.mouse.move(a[0], a[1] - 60)                                # a click keeps it open
                self.assertTrue(box.is_visible())
                page.keyboard.press('Escape')
                self.assertFalse(box.is_visible())

    def test_where_a_number_comes_from_in_the_file(self):
        """The paper on its own, without the window."""
        p = qp.run(self.reaction(), output=self.at('out'), formats=['html'])
        for size in ((1300, 700), (600, 700)):
            with self.subTest(size=size):
                page = self.browser.new_page(viewport={'width': size[0], 'height': size[1]})
                self.addCleanup(page.close)
                page.goto(pathlib.Path(p.outputs['html']).as_uri())
                for x in page.query_selector_all('td [data-k]')[::7]:
                    page.mouse.move(1, 1)
                    x.scroll_into_view_if_needed()
                    x.hover()
                    a, b = x.bounding_box(), page.query_selector('#from').bounding_box()
                    self.assertTrue(b['x'] >= 0 and b['y'] >= 0 and b['x'] + b['width'] <= size[0] and b['y'] + b['height'] <= size[1], (x.text_content(), a, b))
                    self.assertAlmostEqual(min(abs(b['y'] - a['y'] - a['height']), abs(a['y'] - b['y'] - b['height'])), 7, delta=1.5)

    def test_the_figure_is_right_at_every_size(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        for width in (1440, 1920, 1100, 900, 700):
            with self.subTest(width=width):
                page.set_viewport_size({'width': width, 'height': 1000})
                page.wait_for_timeout(200)
                svg = self.paper().query_selector('figure svg')
                svg.scroll_into_view_if_needed()
                svg.screenshot(path=self.at('figure.png'))
                if PICTURES:
                    os.makedirs(PICTURES, exist_ok=True)
                    svg.screenshot(path=os.path.join(PICTURES, '%s_figure_%d.png' % (self.engine, width)))
                off = svg.evaluate('''svg => { const axis = svg.querySelector('line'), a = axis.getBoundingClientRect(), at1 = axis.y1.baseVal.value, k = a.height / (axis.y2.baseVal.value - at1), out = [];
                    for (const t of svg.querySelectorAll('text:not([transform])')) { const r = t.getBoundingClientRect(),
                        x = (a.left + a.right) / 2 + (t.getAttribute('x') - axis.x1.baseVal.value) * k, y = a.top + (t.getAttribute('y') - at1) * k,
                        at = t.getAttribute('text-anchor') === 'end' ? r.right : (r.left + r.right) / 2;
                        if (Math.abs(at - x) > 4 || y < r.top + r.height * .6 || y > r.bottom) out.push([t.textContent, Math.round(at - x), Math.round(r.top - y), Math.round(r.bottom - y)]) } return out }''')
                self.assertEqual(off, [])                                       # every label stands where it belongs beside the axis

    def test_both_columns_are_filled(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        ends = self.paper().evaluate('''() => { const e = document.querySelector('.cols'), r = e.getBoundingClientRect(), out = [0, 0];
            for (const x of e.querySelectorAll('p, figure, .tab')) for (const q of x.getClientRects()) { const k = +(q.left > (r.left + r.right) / 2 - 6); out[k] = Math.max(out[k], q.bottom - r.top) } return out }''')
        self.assertGreater(min(ends) / max(ends), .75, ends)

    def test_a_heading_stays_with_its_text(self):
        """Safari and Firefox do not know "break-after: avoid", and left a heading alone at the end of a column."""
        self.start('--gui', self.reaction())
        self.opened()
        alone = self.paper().evaluate('''() => { const box = document.querySelector('.cols'), out = [], left = x => { const r = document.createRange(); r.selectNodeContents(x); return r.getClientRects()[0].left };
            for (let a = 1; a < 10; a++) for (let b = 1; b < 10; b++) { box.innerHTML = [a, b, 4].map(n => `<h2>Heading</h2><p>${'word '.repeat(13 * n)}</p>`).join('');
                for (const h of box.querySelectorAll('h2')) if (Math.abs(left(h) - left(h.nextElementSibling)) > 60) out.push([a, b]) } return out }''')
        self.assertEqual(alone, [])

    def test_a_reference_stays_in_one_column(self):
        self.start('--gui', self.reaction())
        self.opened()
        torn = self.paper().evaluate('''() => { const box = document.querySelector('.cols'), out = [];
            for (let a = 1; a < 7; a++) { box.innerHTML = '<h2>References</h2><ol>' + `<li>${'word '.repeat(9)}</li>`.repeat(a) + `<li>${'word '.repeat(48)}</li>`.repeat(5) + '</ol>';
                for (const x of box.querySelectorAll('li')) { const r = document.createRange(); r.selectNodeContents(x); const left = [...r.getClientRects()].map(q => q.left); if (Math.max(...left) - Math.min(...left) > 60) out.push(a) } } return out }''')
        self.assertEqual(torn, [])

    def test_the_columns_of_the_coordinates_start_together(self):
        self.start().click('#example')
        self.becomes(lambda: 'TS' in self.names(), True)
        tops = self.paper().evaluate('''() => { const box = document.querySelector('.xyz').getBoundingClientRect(), out = [], w = document.createTreeWalker(document.querySelector('.xyz'), NodeFilter.SHOW_TEXT);
            while (w.nextNode()) { const r = document.createRange(); r.selectNodeContents(w.currentNode);
                for (const q of r.getClientRects()) if (q.width > 1) { const k = Math.floor((q.left + 2 - box.left) / (box.width / 3)); out[k] = Math.min(out[k] ?? 1e9, q.top - box.top) } } return out }''')
        self.assertEqual(len(tops), 3)
        self.assertLess(max(tops) - min(tops), 1, tops)

    def test_the_number_of_a_line_is_never_torn(self):
        """The name of the file before it can be long, and breaks instead."""
        for k in range(14):
            gau(self.at('c%02d_%s.log' % (k, 'x' * (k + 8))), -158. + .001 * k, '# opt freq b3lyp/6-31g(d)', chain(50 + 10 * k), ZPE=.13, dH=.14, dG=.1, freqs=(50., 900.))
            gau(self.at('d%02d_%s.log' % (k, 'x' * (k + 8))), -158., '# opt freq b3lyp/6-31g(d)', chain(50 + 10 * k), post=[' Error termination via Lnk1e in l502.exe'], end=False)
        page = self.start('--gui', self.dir, size=(1200, 900))
        self.becomes(lambda: len(self.names()), 14)
        for name, where, css in (('paper', self.paper(), '.si small'), ('left', page, '.item b')):
            got = where.eval_on_selector_all(css, LAST_NUMBER)
            self.assertEqual((len(got) > 13, set(got)), (True, {1}), (name, got))

    def test_long_names_stay_on_the_page(self):
        """A table that is wider than the page loses its last columns in the PDF."""
        for n, name in enumerate(('{0}/{0}_from_the_second_scan_b3lyp_631gd_opt_freq.log', 'step_one_of_the_long_way/{0}/{0}_b3lyp_631gd_opt_freq.log', '{0}_from_the_second_scan_b3lyp_631gd_opt_freq.log')):
            with self.subTest(name):
                for state, E, turn, freq in (('R', -3158., 180, 50.), ('TS', -3157.97, 120, -600.), ('P', -3158.01, 60, 60.)):
                    gau(self.at('in%d' % n, name.format(state)), E, '# opt%s freq b3lyp/6-31g(d)' % ('=(ts,calcfc)' * (state == 'TS')), chain(turn), ZPE=.13, dH=.14, dG=.1, freqs=(freq, 900.))
                gau(self.at('in%d' % n, 'old', 'that_broke_off_%s.log' % ('x' * 150)), -1., end=False)
                p = qp.run(self.at('in%d' % n), output=self.at('out%d' % n), formats=['html'])
                page = self.browser.new_page(viewport={'width': 680, 'height': 1000})
                self.addCleanup(page.close)
                page.goto(pathlib.Path(p.outputs['html']).as_uri())
                page.emulate_media(media='print')
                over = page.evaluate("""() => { const edge = document.querySelector('main').getBoundingClientRect().right; return [...document.querySelectorAll('.si table')].map(t => Math.round(t.getBoundingClientRect().right - edge)) }""")
                self.assertEqual((len(over), max(over + [0])), (2, 0))
                self.assertEqual(set(page.eval_on_selector_all('.si small', LAST_NUMBER)), {1})

    def test_both_columns_begin_at_the_same_height(self):
        for k in range(9):                                                      # so many that the figure goes across, with columns above and below it
            gau(self.at('sp', 'S%d.log' % k), -158. + .01 * (k % 3), '# b3lyp/6-31g(d)', chain(60 + 13 * k))
        for name, folder in (('nine', self.at('sp')), ('three', self.reaction())):
            p = qp.run(folder, output=self.at('out_' + name), formats=['html'], type='reaction')
            page = self.browser.new_page(viewport={'width': 1300, 'height': 900})
            self.addCleanup(page.close)
            page.goto(pathlib.Path(p.outputs['html']).as_uri())
            tops = page.eval_on_selector_all('.cols', """all => all.map(c => { const edge = c.getBoundingClientRect(), r = [...c.children].flatMap(e => [...e.getClientRects()]);
                const first = x => x.length ? Math.min(...x.map(a => a.top)) - edge.top : null; return [first(r.filter(a => a.left < edge.left + 60)), first(r.filter(a => a.left > edge.left + edge.width / 2))] })""")
            self.assertTrue(tops, name)
            for left, right in tops:                                            # a short part may leave the right column empty, never the left one
                self.assertIsNotNone(left, (name, tops))
                self.assertAlmostEqual(left, 0, delta=1, msg=(name, tops))
                self.assertAlmostEqual(right or 0, 0, delta=1, msg=(name, tops))

    def test_copied_coordinates(self):
        page = self.start()
        page.click('#example')
        self.becomes(lambda: 'TS' in self.names(), True)
        paper = self.paper()
        paper.evaluate("() => { const t = document.createElement('textarea'), p = document.createElement('p'); t.id = 'to'; p.id = 'plain'; p.textContent = 'control'; document.body.append(t, p) }")

        def copied(what):
            paper.focus('#to')                                                  # the keys go to the paper
            paper.evaluate('what => { document.activeElement.blur(); getSelection().selectAllChildren(document.querySelector(what)) }', what)
            page.keyboard.press('ControlOrMeta+c')
            paper.fill('#to', '')
            paper.focus('#to')
            page.keyboard.press('ControlOrMeta+v')
            page.wait_for_timeout(100)
            return paper.input_value('#to')
        if copied('#plain').strip() != 'control':
            self.skipTest('this browser copies nothing here')
        rows = [x.split('\t') for x in copied('.xyz').splitlines() if x.strip()]
        self.assertEqual([x for x in rows if len(x) != 4], [['butadiene'], ['ethylene'], ['TS'], ['cyclohexene']])
        self.assertEqual(len(rows), 4 + 10 + 6 + 16 + 16)
        self.assertEqual(rows[4], ['H', '-2.568707', ' 1.058577', ' 0.000000'])

    def test_layout(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        for width, height in ((1920, 1080), (1280, 720), (1024, 768), (861, 700), (860, 700), (600, 900), (390, 844)):
            with self.subTest(width=width):
                page.set_viewport_size({'width': width, 'height': height})
                page.wait_for_timeout(100)
                self.becomes(lambda: page.evaluate('document.documentElement.scrollWidth <= innerWidth'), True)
                paper = self.paper()
                self.assertLessEqual(paper.evaluate('document.documentElement.scrollWidth - document.documentElement.clientWidth'), 1)
                for x in ('#pdf', '#docx', '#zip', '#again', '.row >> nth=0', '[data-key=title]'):
                    a = page.locator(x).bounding_box()
                    self.assertTrue(a['x'] >= 0 and a['x'] + a['width'] <= width and a['height'] >= 24, (x, a))
                self.picture('%d' % width)

    def saved(self, button):
        with self.page.expect_download(timeout=30000) as d:
            self.page.click(button)
        name, path = d.value.suggested_filename, self.at('saved')
        d.value.save_as(path)
        with open(path, 'rb') as f:
            return name, f.read()

    def test_the_letters_stay_sharp(self):
        """Safari draws a page at its own size and stretches that, if the frame around it is scaled. So the paper scales itself."""
        page = self.start('--gui', self.reaction())
        self.opened()
        main = lambda: self.place(self.paper().query_selector('main'))
        for width, scale in ((1097, .888), (1300, 1.144), (1440, 1.32), (1920, 1.35)):
            with self.subTest(width=width):
                page.set_viewport_size({'width': width, 'height': 700})
                self.assertEqual(page.evaluate('getComputedStyle(frame).transform'), 'none')
                self.becomes(lambda: page.evaluate('Number(scale)'), scale)
                self.paper().evaluate('scrollTo(0, 0)')
                (left, top, right, _), stage = main(), page.evaluate('() => { const r = stage.getBoundingClientRect(); return [r.left, r.top, r.right] }')
                self.assertAlmostEqual(right - left, scale * 210 / 25.4 * 96, delta=2)
                self.assertAlmostEqual(left - stage[0], stage[2] - right, delta=18)                     # in the middle, beside the bar for scrolling
                self.assertAlmostEqual(top - stage[1], scale * 24, delta=1)
                self.paper().evaluate('scrollTo(0, 1e6)')
                self.assertAlmostEqual(700 - main()[3], scale * 48, delta=2)                            # and nothing is below it
        heading = self.paper().query_selector('h2:has-text("Results")')
        heading.evaluate('e => scrollTo(0, scrollY + e.getBoundingClientRect().top)')
        for width, scale in ((1300, 1.144), (1097, .888), (1440, 1.32)):
            page.set_viewport_size({'width': width, 'height': 700})
            self.becomes(lambda: page.evaluate('Number(scale)'), scale)
            self.assertAlmostEqual(self.place(heading)[1], page.evaluate('stage.getBoundingClientRect().top'), delta=3)      # what was read stays where it was
        page.emulate_media(media='print')
        self.assertIn(self.paper().evaluate('getComputedStyle(document.body).transform'), ('none', ''))         # Firefox says nothing about what is not to be seen

    def test_the_box_of_a_number_goes_with_the_mouse(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        box, number = (lambda: self.paper().is_visible('#from')), self.paper().query_selector('td [data-k]')
        number.hover()
        self.becomes(box, True)
        page.mouse.move(100, 200)                                               # a fast hand is out of the paper at once
        self.becomes(box, False)
        number.click()                                                          # after a click it stays
        page.mouse.move(100, 200)
        page.wait_for_timeout(300)
        self.assertTrue(box())

    def test_a_browser_that_does_not_hand_out_what_it_draws(self):
        """Against fingerprinting, Firefox can give stripes instead. They must not get into the Word file. Safari without graphics stops with an error."""
        page = self.start('--gui', self.reaction(), QM2PAPER_BROWSER='')
        self.opened()
        for name, way in (('stripes', '''() => {
            const pen = CanvasRenderingContext2D.prototype, sheet = HTMLCanvasElement.prototype, read = pen.getImageData, out = sheet.toDataURL;
            pen.getImageData = function (...a) { const d = read.apply(this, a); d.data.fill(90); return d };
            sheet.toDataURL = function (...a) { const g = this.getContext('2d'); g.fillStyle = '#5a5a5a'; g.fillRect(0, 0, this.width, this.height); return out.apply(this, a) } }'''),
                          ('error', "() => { CanvasRenderingContext2D.prototype.getImageData = () => { throw new DOMException('The object is in an invalid state.', 'InvalidStateError') } }")):
            with self.subTest(name):
                page.evaluate(way)
                self.saved('#docx')
                with zipfile.ZipFile(self.at('saved')) as z:
                    self.assertEqual({len(z.read(x)) for x in z.namelist() if x.endswith('.png')}, {len(base64.b64decode(qp.BLANK))})
                self.becomes(lambda: page.inner_text('#wrong')[:14], 'No PNG figures')

    def test_drawings_without_graphics(self):
        """Safari on a machine without them reads only what it was told that it would have to read."""
        page = self.start('--gui', self.reaction(), QM2PAPER_BROWSER='')
        self.opened()
        page.evaluate('''() => {
            const sheet = HTMLCanvasElement.prototype, pen = CanvasRenderingContext2D.prototype, get = sheet.getContext, read = pen.getImageData, out = sheet.toDataURL, told = new WeakSet();
            sheet.getContext = function (kind, how) { if (how && how.willReadFrequently) told.add(this); return get.call(this, kind, how) };
            pen.getImageData = function (...a) { if (!told.has(this.canvas)) throw new DOMException('The object is in an invalid state.', 'InvalidStateError'); return read.apply(this, a) };
            sheet.toDataURL = function (...a) { return told.has(this) ? out.apply(this, a) : 'data:,' } }''')
        self.saved('#docx')
        with zipfile.ZipFile(self.at('saved')) as z:
            self.assertGreater(min(len(z.read(x)) for x in z.namelist() if x.endswith('.png')), 10000)
        self.assertFalse(page.is_visible('#wrong'))

    def test_links_in_the_paper(self):
        """They lead to a place in the paper. They must not load anything into its frame."""
        page = self.start('--gui', self.reaction(), size=(1440, 500))
        for again in (False, True):
            self.opened()
            paper = self.paper()
            self.assertEqual(paper.evaluate('scrollY'), 0)
            paper.locator('a[href^="#r"]').last.click()
            self.becomes(lambda: self.paper().evaluate('scrollY') > 300, True)
            self.assertIn('Computational methods', self.text())
            self.assertEqual(page.evaluate('[frames.length, document.querySelectorAll("iframe").length]'), [1, 1])
            page.select_option('[data-key=unit0]', 'eV')
            self.says('eV')
            self.assertGreater(self.paper().evaluate('scrollY'), 300)           # and a change leaves it where it is
            page.select_option('[data-key=unit0]', 'kcal/mol')
            if not again:
                self.says('kcal/mol')
                page.reload()

    def test_downloads(self):
        page = self.start('--gui', self.reaction(), QM2PAPER_BROWSER='')
        self.opened()
        page.fill('[data-key=title]', 'Just typed')                             # and taken along although the paper is not made again yet
        name, data = self.saved('#docx')
        self.assertEqual(name, os.path.basename(self.dir) + '.docx')
        with zipfile.ZipFile(self.at('saved')) as z:
            self.assertIn('Just typed', z.read('word/document.xml').decode())
            pictures = [z.read(x) for x in z.namelist() if x.endswith('.png')]
        self.assertGreater(len(pictures), 1)
        for k, png in enumerate(pictures):                                      # drawn by this browser
            size, body, at = (int.from_bytes(png[16:20], 'big'), int.from_bytes(png[20:24], 'big')), b'', 8
            while at < len(png):
                n = int.from_bytes(png[at:at + 4], 'big')
                body += png[at + 8:at + 8 + n] if png[at + 4:at + 8] == b'IDAT' else b''
                at += n + 12
            raw = zlib.decompress(body)
            self.assertGreater(size[0], 1500)
            self.assertGreater(len(raw) - raw.count(0) - raw.count(255), 20000, 'an empty picture')
            if PICTURES:
                os.makedirs(PICTURES, exist_ok=True)
                with open(os.path.join(PICTURES, '%s_word_%d.png' % (self.engine, k)), 'wb') as f:
                    f.write(png)
        name, data = self.saved('#zip')
        self.assertEqual(name, os.path.basename(self.dir) + '_paper.zip')
        with zipfile.ZipFile(self.at('saved')) as z:
            names = {x.partition('/')[2] for x in z.namelist()}
        self.assertLessEqual({'paper.docx', 'paper.html', 'paper.json', 'numbers.csv', 'structures.xyz', 'figures/Figure_1.svg', 'figures/Figure_1.png'}, names)
        self.becomes(lambda: page.inner_text('#wrong')[:7], 'No PDF:')
        self.assertEqual(page.locator('#get button').all_inner_texts(), ['PDF', 'Word', 'All files'])

    def test_pdf(self):
        if not qp.browser():
            self.skipTest('no Chrome or Edge')
        page = self.start('--gui', self.reaction())
        self.opened()
        name, data = self.saved('#pdf')
        self.assertEqual((name, data[:5]), (os.path.basename(self.dir) + '.pdf', b'%PDF-'))
        name, data = self.saved('#zip')
        with zipfile.ZipFile(self.at('saved')) as z:
            self.assertIn('paper.pdf', {x.partition('/')[2] for x in z.namelist()})
        self.assertFalse(page.is_visible('#wrong'))

    def test_printing_where_nothing_can_make_the_pdf(self):
        page = self.start('--gui', self.reaction(), QM2PAPER_BROWSER='')
        self.opened()
        page.evaluate("() => { frame.contentWindow.print = () => window.printed = frame.contentDocument.querySelector('h1').textContent }")
        page.fill('[data-key=title]', 'Just typed')
        page.click('#pdf')
        self.becomes(lambda: page.evaluate('window.printed'), 'Just typed')

    def test_the_address_on_the_printed_pages(self):
        """Browsers put it there, that of the window or that of the paper. For that time it goes without the secret."""
        page = self.start('--gui', self.reaction(), QM2PAPER_BROWSER='')
        self.opened()
        full = page.evaluate('location.href')
        self.assertIn('?t=', full)
        plain = full[:full.index('?')]
        page.evaluate("() => { window.printed = []; frame.contentWindow.print = () => printed.push(location.href, frame.contentWindow.location.href) }")
        page.click('[data-key=authors]')
        page.keyboard.press('ControlOrMeta+p')
        self.becomes(lambda: page.evaluate('printed'), [plain] * 2)
        page.fill('[data-key=title]', 'Changed')
        page.click('#pdf')
        self.becomes(lambda: page.evaluate('printed'), [plain] * 4)
        self.assertEqual(page.evaluate('location.href'), full)
        page.reload()                                           # and the window finds its way
        self.says('Changed')

    def test_away_and_back(self):
        """Safari gives a frame back the address it had, which must not come over the paper."""
        page = self.start('--gui', self.reaction())
        self.opened()
        page.evaluate('() => { frame.contentWindow.print = () => 0 }')
        for title, printed in (('Changed', False), ('Printed', True), ('Again', True)):
            with self.subTest(title):
                page.fill('[data-key=title]', title)
                self.says(title)
                if printed:
                    page.evaluate('printout()')
                page.goto('about:blank')
                page.go_back()
                self.says(title)
                page.wait_for_timeout(300)
                self.says(title)
                page.evaluate('() => { frame.contentWindow.print = () => 0 }')

    def test_the_print_key(self):
        """It prints the paper, not the window with a piece of the paper."""
        page = self.start('--gui', self.reaction())
        self.opened()
        page.evaluate("() => { window.printed = []; window.print = () => printed.push('window'); frame.contentWindow.print = () => printed.push(frame.contentDocument.querySelector('h1').textContent) }")
        self.paper().click('h1')
        page.keyboard.press('ControlOrMeta+p')
        self.becomes(lambda: page.evaluate('printed'), ['Gibbs energy profile of C4H2'])
        page.wait_for_timeout(300)                                              # Firefox needs a moment to go from one page to the other
        page.click('[data-key=authors]')
        page.keyboard.press('ControlOrMeta+p')
        self.becomes(lambda: page.evaluate('printed'), ['Gibbs energy profile of C4H2'] * 2)
        page.fill('[data-key=title]', 'Changed')                                # what was typed is in it
        page.keyboard.press('ControlOrMeta+p')
        self.becomes(lambda: page.evaluate('printed.slice(2)'), ['Changed'])
        page.emulate_media(media='print')                                       # from the menu of the browser
        self.assertEqual([x for x in ('header', '#side', '#stage') if page.is_visible(x)], [])
        self.assertIn('PDF', page.evaluate("getComputedStyle(document.body, '::before').content"))

    def test_what_safari_prints(self):
        """It prints no columns, and a line that is in some is cut through the middle at the end of a page."""
        p = qp.run(os.path.join(os.path.dirname(qp.__file__), 'examples', 'diels-alder'), output=self.at('out'), formats=['html'])
        page = self.browser.new_page(viewport={'width': 680, 'height': 1000})
        self.addCleanup(page.close)
        page.goto(pathlib.Path(p.outputs['html']).as_uri())
        page.emulate_media(media='print')
        self.assertEqual(set(page.evaluate("[...document.querySelectorAll('.cols, .xyz')].map(x => getComputedStyle(x).columnCount)")), {'auto'} if self.engine == 'webkit' else {'2', '3'})
        if self.engine == 'webkit':                             # the structures stand side by side all the same
            at = page.evaluate("[...document.querySelectorAll('.xyz pre')].map(x => x.getBoundingClientRect()).map(r => [Math.round(r.left), Math.round(r.top), Math.round(r.bottom)])")
            self.assertEqual((len({x[0] for x in at[:3]}), len({x[1] for x in at[:3]}), at[3][0]), (3, 1, at[0][0]), at)
            self.assertGreaterEqual(at[3][1], max(x[2] for x in at[:3]))
            row = page.evaluate("""() => { const r = [...document.querySelectorAll('.si tr')].find(x => x.querySelector('small')), a = r.cells[1], t = a.getBoundingClientRect(), s = a.querySelector('small').getBoundingClientRect();
                return [...r.cells].map(c => { const x = getComputedStyle(c, '::before'); return [x.display, parseFloat(x.height) >= s.bottom - t.top - 4] }) }""")
            self.assertEqual(row, [['inline-block', True]] * len(row))      # a number and its source are one piece: Safari tears the rows of tables

    def test_letters_at_the_edge_of_a_page(self):
        """Chrome prints a page of 680.3 pixels that it laid out with 681, and cuts off what is beyond."""
        p = qp.run(os.path.join(os.path.dirname(qp.__file__), 'examples', 'diels-alder'), output=self.at('out'), formats=['html'])
        page = self.browser.new_page(viewport={'width': 681, 'height': 1000})
        self.addCleanup(page.close)
        page.goto(pathlib.Path(p.outputs['html']).as_uri())
        page.emulate_media(media='print')
        self.assertLessEqual(max(page.evaluate("[...document.querySelector('main').children].map(e => e.getBoundingClientRect().right)")), 680.3)

    def test_a_long_table_fills_both_columns(self):
        """Firefox breaks no table between two columns, and prints only half of the row at the end of a page."""
        self.write('k.csv', 'Variant,kcat (s-1),error\n' + ''.join('A%dG,%.1f,0.%d\n' % (k, k * 7 % 40 + 1, k % 9 + 1) for k in range(123)))
        p = qp.run(self.at('k.csv'), output=self.at('out'), formats=['html'])
        page = self.browser.new_page(viewport={'width': 900, 'height': 1000})
        self.addCleanup(page.close)
        page.goto(pathlib.Path(p.outputs['html']).as_uri())
        page.wait_for_selector('.long')
        rows = page.evaluate("[...document.querySelectorAll('.long tr')].map(x => x.getBoundingClientRect()).map(r => [Math.round(r.left), r.top, r.bottom, r.width])")
        columns = [[r for r in rows if r[0] == x] for x in sorted({r[0] for r in rows})]
        self.assertEqual((len(rows), len(columns)), (124, 2))
        self.assertLess(abs(len(columns[0]) - len(columns[1])), 6)
        cells = page.evaluate("""() => { const at = c => { const r = document.createRange(); r.selectNodeContents(c); return r.getBoundingClientRect() };          // of the text: the box of a cell may end in the next column
            return [...document.querySelectorAll('.long tr')].map(x => [...x.cells].map(at)).map(r => r.map(c => [c.right - r[0].left, Math.round((c.top + c.bottom) / 2 - (r[0].top + r[0].bottom) / 2)])) }""")
        self.assertLess(max(abs(y) for r in cells[1:] for _, y in r), 3)                         # the cells of a row stand side by side
        for x in list(zip(*([x for x, _ in r] for r in cells)))[1:]:                            # and under each other
            self.assertLess(max(x) - min(x), 2)

    def test_where_the_browser_keeps_nothing(self):
        """Somebody may forbid pages to store anything. Then a reload starts again, and that is all."""
        page = self.start('--gui', self.reaction())
        self.opened()
        for name, way in (('forbidden', "Object.defineProperty(window, 'sessionStorage', {get() { throw new DOMException('no', 'SecurityError') }})"),
                          ('full', "{ const all = {}; Object.defineProperty(window, 'sessionStorage', {get: () => new Proxy(all, {set(o, k, v) { if (k === 'spec') throw new DOMException('no', 'QuotaExceededError'); o[k] = v; return true }})}) }")):
            with self.subTest(name):
                page.add_init_script(way)
                page.goto(page.url)
                self.opened()
                page.fill('.row input >> nth=0', 'Reactant')
                self.says('above Reactant')
                page.select_option('[data-key=unit0]', 'kJ/mol')
                self.becomes(self.values, ['0.0', '78.8', '−26.3'])
                self.assertFalse(page.is_visible('#wrong'))

    def test_the_program_was_stopped(self):
        folder, port = self.reaction(), str(free_port())
        page = self.start('--gui', folder, '--port', port)
        self.opened()
        self.stop(self.program)
        page.select_option('[data-key=unit0]', 'eV')
        gone = 'qm2paper has stopped. Start it again in the terminal.'
        self.becomes(lambda: page.is_visible('#wrong') and page.inner_text('#wrong'), gone)
        page.evaluate('wrong()')
        page.set_input_files('#filesinput', self.at('R', 'opt.log'))
        self.becomes(lambda: page.is_visible('#wrong') and page.inner_text('#wrong'), gone)
        self.run_program('--gui', folder, '--port', port)       # and it was started again: the page in the browser is still the old one
        page.select_option('[data-key=unit0]', 'kJ/mol')
        self.becomes(lambda: page.inner_text('#wrong'), 'This page belongs to an earlier start of qm2paper. Open the address it printed in the terminal.')
        self.errors = []

    def test_from_a_long_list_of_folders(self):
        folder = self.reaction()
        for k in range(60):
            os.makedirs(self.at('zz%02d' % k))
        page = self.start(size=(1440, 400))
        self.becomes(lambda: page.locator('.list button').count(), 64)
        page.locator('.list button').last.scroll_into_view_if_needed()
        self.assertGreater(page.evaluate('side.scrollTop'), 500)
        page.click('.foot button')
        self.opened()
        self.assertEqual(page.evaluate('side.scrollTop'), 0)
        page.evaluate('side.scrollTop = 150')
        page.select_option('[data-key=unit0]', 'eV')
        self.says('eV')
        self.assertEqual(page.evaluate('side.scrollTop'), 150)                  # a change leaves it where it was

    def test_the_next_start_in_the_same_tab(self):
        port = str(free_port())
        for folder, names in (('one', 'R TS P'), ('two', 'A TS B')):
            for name, E, turn in zip(names.split(), (-158, -157.97, -158.01), (180, 120, 60)):
                gau(self.at(folder, name + '.log'), E, '# %s freq b3lyp/6-31g(d)' % ('opt=(ts,calcfc)' if name == 'TS' else 'opt'), chain(turn), ZPE=.13, dH=.14, dG=.1,
                    freqs=(-600. if name == 'TS' else 50., 900.))
        page = self.start('--gui', self.at('one'), '--port', port)
        self.becomes(self.names, ['R', 'TS', 'P'])
        page.locator('.row input').first.fill('Mine')
        self.says('Mine')
        self.stop(self.program)
        page.goto(self.run_program('--port', port))             # without a folder: the work is still there
        self.becomes(self.names, ['Mine', 'TS', 'P'])
        self.stop(self.program)
        page.goto(self.run_program('--gui', self.at('two'), '--port', port))
        self.becomes(self.names, ['A', 'TS', 'B'])

    def test_a_copy_of_the_tab(self):
        """Browsers can duplicate a tab, with what it keeps. Each one takes home the paper that it shows."""
        one = self.start('--gui', self.reaction())
        self.opened()
        two = one.context.new_page()
        two.add_init_script('for (const [k, v] of Object.entries(%s)) if (!sessionStorage[k]) sessionStorage[k] = v' % json.dumps(one.evaluate('({...sessionStorage})')))
        two.goto(one.url)
        self.page = two
        self.opened()
        self.assertEqual(two.evaluate('tab'), one.evaluate('tab'))
        two.fill('[data-key=title]', 'The copy')
        self.becomes(lambda: self.text('h1'), 'The copy')
        for page, want in ((one, 'Gibbs energy profile of C4H2'), (two, 'The copy'), (one, 'Gibbs energy profile of C4H2')):
            self.page = page
            self.assertEqual(self.text('h1'), want)
            _, data = self.saved('#docx')
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                first = re.search(r'<w:p>.*?</w:p>', z.read('word/document.xml').decode(), re.S).group()
            self.assertEqual(re.sub(r'<[^>]+>', '', first), want)

    def test_open_another_right_after_a_change(self):
        page = self.start('--gui', self.reaction())
        self.opened()
        page.evaluate('''() => { change(() => { spec.title = 'New' }, 1); setTimeout(() => document.querySelector('#again').click(), 3) }''')
        self.becomes(lambda: page.locator('.list button').count() > 2, True)
        page.wait_for_timeout(700)
        seen = lambda: (page.is_visible('#stage iframe'), page.locator('.list button').count() > 2, page.is_visible('#get'), page.is_visible('#empty'))
        self.assertEqual(seen(), (False, True, False, True))
        page.click('.foot button')
        self.opened()

        def slow(route):
            time.sleep(1)
            route.continue_()
        page.route('**/api/paper', slow)                                        # the next paper is long on its way
        page.select_option('[data-key=unit0]', 'eV')
        page.click('#again')
        self.becomes(seen, (False, True, False, True))
        page.wait_for_timeout(700)
        self.assertEqual(seen(), (False, True, False, True))
        page.click('.foot button')
        self.opened()

    def test_the_program_was_stopped_before_the_paper_is_taken_home(self):
        page = self.start('--gui', self.reaction(), '--port', str(free_port()))
        self.opened()
        self.stop(self.program)
        page.click('#docx')
        self.becomes(lambda: page.is_visible('#wrong') and page.inner_text('#wrong'), 'qm2paper has stopped. Start it again in the terminal.')
        self.becomes(lambda: (page.inner_text('#docx'), page.is_enabled('#docx')), ('Word', True))
        self.assertIn('18.8 kcal/mol', self.text())             # the last one stays in view
        self.errors = []


for engine in (BROWSERS or 'chromium firefox webkit').split():
    name = 'Window_' + engine
    globals()[name] = type(name, (Clicks, base.Reaction), {'engine': engine, '__module__': __name__})
del engine, name


if __name__ == '__main__':
    unittest.main()
