#!/usr/bin/env python3
"""Reproduce selected final figures and panels; no model download or inference."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time


ENVIRONMENT_PROBE = """
import importlib.metadata as m, json, os, platform, sys
names = json.loads(sys.argv[1])
versions = {name:m.version(name) for name in names}
assert versions['pypdf'].split('.')[0] == '6', 'Final figures require pypdf >=6,<7'
if 'reportlab' in versions:
    assert versions['reportlab'].split('.')[0] == '4', 'Final figures require reportlab >=4,<5'
print('__GROSEQ_REPORT__'+json.dumps(dict(executable=sys.executable,python=platform.python_version(),packages=versions,
      pythonpath=os.environ.get('PYTHONPATH',''),venv=sys.prefix != sys.base_prefix)))
"""

PDF_CHECK = """
import json, pathlib, sys, pymupdf as fitz
records = []
for item in json.loads(sys.argv[1]):
    path = pathlib.Path(item['path'])
    assert path.is_file() and path.stat().st_size > 0, str(path)
    with fitz.open(path) as doc:
        assert len(doc) == item.get('pages',1), str(path)
        page = doc[0]
        mm = [page.rect.width * 25.4 / 72, page.rect.height * 25.4 / 72]
        assert all(abs(a-b) < .1 for a,b in zip(mm,item['page_mm'])), (str(path),mm,item['page_mm'])
        spans = [s for b in page.get_text('dict')['blocks'] if 'lines' in b for line in b['lines'] for s in line['spans'] if s['text'].strip()]
        assert spans, 'No extractable text: '+str(path)
        fonts = sorted({s['font'] for s in spans})
        assert all('Arial' in f for f in fonts), (str(path),fonts)
        records.append(dict(figure=item['figure'],path=str(path),bytes=path.stat().st_size,pages=1,page_mm=mm,fonts=fonts))
print('__GROSEQ_REPORT__'+json.dumps(dict(passed=True,documents=records,scope='Figure-specific page/text/font checks; not visual or pixel-equivalence certification.')))
"""

PDF_CHECK_FIGURE3 = """
import json, pathlib, sys
from pypdf import PdfReader
sys.path.insert(0, sys.argv[2])
from verify_figure3 import inspect_pdf
records = []
for item in json.loads(sys.argv[1]):
    path = pathlib.Path(item['path'])
    record = inspect_pdf(path, item['page_mm'], item.get('pages',1))
    assert PdfReader(path).pages[0].extract_text().strip(), 'No extractable text'
    record.update(figure=item['figure'], path=str(path), bytes=path.stat().st_size)
    records.append(record)
print('__GROSEQ_REPORT__'+json.dumps(dict(passed=True,documents=records,scope='Figure 3 page/text/embedded-font checks; not visual or pixel-equivalence certification.')))
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    available = ('figure1','figure2','figure3','figureS1','figureS2')
    parser.add_argument('--figures', nargs='+', choices=available, default=list(available),
                        help='Figures to reproduce; default all five. Figure 3 alone does not require R.')
    parser.add_argument('--python', default=sys.executable, help='Python executable with the final-figure dependencies')
    parser.add_argument('--rscript', default='Rscript', help='Rscript executable; R with Cairo is required for Figure 2')
    parser.add_argument('--font-dir', type=Path, default=Path(os.environ.get('GROSEQ_FONT_DIR', 'C:/Windows/Fonts')),
                        help='Licensed Arial TTF directory; Arial must also be installed for R/Cairo')
    parser.add_argument('--pdftoppm', default=os.environ.get('PDFTOPPM','pdftoppm'),
                        help='Poppler pdftoppm executable for complete Figure 3 preview and pixel checks')
    parser.add_argument('--output-dir', type=Path, help='Parent directory for the selected figures; default figure/results')
    parser.add_argument('--report-dir', type=Path, help='Default: <output-dir>/reproduction_validation')
    parser.add_argument('--dry-run', action='store_true', help='Print commands without executing or creating files')
    args = parser.parse_args()
    selected = [name for name in available if name in args.figures]
    root = Path(__file__).resolve().parents[2]
    figure = root/'figure'
    plotting = figure/'plotting'
    output = (args.output_dir or figure/'results').resolve()
    report_dir = (args.report_dir or output/'reproduction_validation').resolve()
    font_dir = args.font_dir.resolve()
    python = shutil.which(args.python) or args.python
    rscript = shutil.which(args.rscript) or args.rscript
    out1, out2, out3, outs1, outs2 = [output/name for name in available]
    source = out1/'source_panels'
    font_args = ['--font-dir', str(font_dir)]
    documents = dict(
        figure1=(out1/'GROseq_combined_v2_A4.pdf',[210,297]),
        figure2=(out2/'figures/GROseq_radar_tracks_with_legend_A4.pdf',[210,297]),
        figure3=(out3/'TSS_TES_Arial_readability_two_pages_A4.pdf',[210,297]),
        figureS1=(outs1/'region_signal_six_panels_A4.pdf',[210,297]),
        figureS2=(outs2/'GROseq_CPM_deciles_grouped_strands_A4.pdf',[210,297]))
    pdf_specs = [dict(figure=name,path=str(documents[name][0]),page_mm=documents[name][1],pages=2 if name=='figure3' else 1) for name in selected]
    if 'figure3' in selected:
        pdf_specs += [dict(figure='figure3',path=str(out3/name),page_mm=[210,297],pages=pages) for name,pages in [('TSS_TES_full_tree_and_all_logos_Arial_A4.pdf',16),('GROseq_JASPAR_all_significant_pairs.pdf',124),('motif_sequence_class_positions_A4.pdf',1),('all68_sequence_class_positions_A4.pdf',6)]]
    packages = ['numpy','matplotlib','Pillow','pypdf']
    if 'figure3' in selected:
        packages += ['scipy']
    if any(name != 'figure3' for name in selected):
        packages += ['reportlab','scipy','pdfplumber','PyMuPDF']
    packages = list(dict.fromkeys(packages))
    commands = [
        ('figure_environment', [python,'-c',ENVIRONMENT_PROBE,json.dumps(packages)]),
        ('figure_dependency_consistency', [python,'-m','pip','check']),
        ('selected_input_identities', [python,str(figure/'scripts/verify_selected_final_inputs.py')]),
    ]
    per_figure = {
      'figure1': [
        ('figure1_source_panels', [python,str(plotting/'figure1/build_source_panels.py'),'--output-dir',str(source)]+font_args),
        ('figure1_composite', [python,str(plotting/'figure1/build_combined_v2.py'),
                               '--source-figure2',str(source/'GROseq_v1_tracks_OLS_correlations_A4.pdf'),
                               '--output-dir',str(out1)]+font_args),
      ],
      'figure2': [
        ('R_cairo', [rscript,'--vanilla','-e','stopifnot(capabilities("cairo")); cat(R.version.string)']),
        ('figure2_composite', [rscript,'--vanilla',str(plotting/'figure2/plot_radar_tracks_composite.R'),'--output-dir',str(out2)]),
        ('figure2_components', [rscript,'--vanilla',str(plotting/'figure2/plot_components.R'),'--component','all','--output-dir',str(out2)]),
        ('figure2_rendered_values', [python,str(figure/'scripts/verify_radar_tracks_inputs.py'),
                                    '--rendered-dir',str(out2),'--report',str(report_dir/'figure2_values.json')]),
      ],
      'figure3': [
        ('figure3_complete_vector_books', [python,str(plotting/'figure3/plot_figure3.py'),
                                          '--output',str(out3),'--skip-previews']+font_args),
        ('figure3_numeric_all_pages_and_pixels', [python,str(plotting/'figure3/verify_figure3.py'),
                                                '--results',str(out3),'--pdftoppm',args.pdftoppm]),
      ],
      'figureS1': [
        ('figureS1_regional', [python,str(plotting/'figureS1/build_region_signal.py'),'--output-dir',str(outs1)]+font_args),
      ],
      'figureS2': [
        ('figureS2_decile_inputs', [python,str(figure/'scripts/verify_decile_inputs.py')]),
        ('figureS2_deciles', [python,str(plotting/'figureS2/run_deciles_final.py'),'--panel','all','--output-dir',str(outs2)]+font_args),
      ],
    }
    for name in selected:
        commands.extend(per_figure[name])
    if any(name!='figure3' for name in selected):
        commands.append(('final_PDF_structure', [python,'-c',PDF_CHECK,json.dumps([x for x in pdf_specs if x['figure']!='figure3'])]))
    if args.dry_run:
        print(json.dumps([{'name':name,'command':command} for name,command in commands],indent=2))
        return 0
    for executable in ([python,rscript] if 'figure2' in selected else [python]):
        if not shutil.which(executable) and not Path(executable).is_file():
            parser.error('Executable not found: '+executable)
    font_names = ['arial.ttf','arialbd.ttf','ariali.ttf','arialbi.ttf']
    for name in font_names:
        if not (font_dir/name).is_file():
            parser.error('Missing licensed Arial font: '+str(font_dir/name))
    report_dir.mkdir(parents=True,exist_ok=True)
    summary = report_dir/'summary.json'
    report = dict(schema_version=2,passed=False,scope='Requested selected final figures and component exports; no model inference or downloads.',
                  figures=selected,
                  root=str(root),output=str(output),font_directory=str(font_dir),steps=[])
    def save():
        summary.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    env = os.environ.copy()
    env.update(CUDA_VISIBLE_DEVICES='',MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1',
               OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',GROSEQ_FONT_DIR=str(font_dir))
    if 'figure2' in selected:
        env['PATH'] = str(Path(rscript).resolve().parent)+os.pathsep+env.get('PATH','')
    started_all = time.monotonic()
    for name, command in commands:
        print('RUN: '+name,flush=True)
        started = time.monotonic()
        result = subprocess.run(command,cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                text=True,encoding='utf-8',errors='replace')
        log = report_dir/(name+'.log')
        log.write_text(result.stdout,encoding='utf-8')
        report['steps'].append(dict(name=name,command=command,returncode=result.returncode,
                                   passed=result.returncode==0,seconds=round(time.monotonic()-started,3),log=str(log)))
        save()
        if result.returncode:
            print('FAIL: '+name+'; see '+str(log),file=sys.stderr)
            return result.returncode
        if name in ('figure_environment','final_PDF_structure'):
            payloads = [line.removeprefix('__GROSEQ_REPORT__') for line in result.stdout.splitlines()
                        if line.startswith('__GROSEQ_REPORT__')]
            if len(payloads) != 1:
                report['error'] = 'Expected exactly one structured report from '+name
                save()
                print('FAIL: '+report['error']+'; see '+str(log),file=sys.stderr)
                return 1
            report[name] = json.loads(payloads[0])
        print('PASS: '+name,flush=True)
    if 'figure3' in selected:
        checked = json.loads((out3/'reproduction_validation.json').read_text(encoding='utf-8'))
        assert checked['passed'] and checked['all_pages_pixel_identical'] and checked['total_pages']==149
        assert [d['generated']['pages'] for d in checked['documents']] == [2,16,124,1,6]
        report['figure3_complete_validation'] = dict(
            report=str(out3/'reproduction_validation.json'),
            pages=[2,16,124,1,6], total_pages=149, all_pages_pixel_identical=True,
            scope='Frozen numerical inputs and 68 descriptive PPM display classes, all vector PDF pages/fonts and same-renderer pixel comparison; no new attribution, seqlet extraction, TF-MoDISco motif discovery or Tomtom.')
    report['seconds'] = round(time.monotonic()-started_all,3)
    report['passed'] = True
    save()
    print('PASS: '+', '.join(selected)+' reproduced; '+str(summary))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
