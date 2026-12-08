#!/usr/bin/env python3
"""Single command-line entry point for the ChemDraw skill.

    python3 <skill>/scripts/cdx.py <command> ...     (Windows: python or py)

Any Python 3.9+ can start it: when the current interpreter lacks
cdxml-toolkit, cdx.py re-launches itself in the toolkit runtime (see
runtime_candidates for the search order). Every tool call goes through the toolkit's
isolated worker, so the native ChemDraw lock, worker timeouts and the JSON
envelope are preserved.
"""
from __future__ import annotations

import argparse
import difflib
import glob
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

SKILL_ROOT = Path(__file__).resolve().parents[1]
REFERENCES = SKILL_ROOT / 'references'
SIGNATURES = REFERENCES / 'mcp-signatures.md'
ENGINES_REFERENCE = REFERENCES / 'engines.md'
# Inventory shards that regen-catalog owns; the curated shards beside them are never touched.
CATALOG_SHARDS = ('chemscript-', 'com-', 'cdxml-attributes-')
BASELINE = SKILL_ROOT / 'runtime.json'
SUMMARY_LIMIT = 6000
REEXEC_FLAG = 'CHEMDRAW_CDX_REEXEC'
# Written by the installer when the runtime lives somewhere cdx.py would not look.
LOCAL_CONFIG = SKILL_ROOT / 'runtime.local.json'


def extras_for(platform):
    """Modules each toolkit extra needs; ChemDraw is driven by COM/.NET on Windows, AppleScript on macOS."""
    windows = platform == 'win32'
    return {'publication': ['openpyxl'], 'scientific': ['numpy', 'scipy', 'matplotlib', 'nmrglue'],
            'office': (['win32com.client'] if windows else []) + ['docx', 'pptx', 'olefile'],
            'analysis': ['pdfplumber', 'fitz'], 'image': ['cv2', 'pytesseract'],
            # macOS answers ChemScript calls with ChemDraw and OPSIN instead of the .NET SDK.
            'chemscript': ['clr'] if windows else ['py2opsin']}


EXTRAS = extras_for(sys.platform)


# ------------------------------------------------------------- runtime bootstrap
def _runs(python, code, timeout):
    """True when `python -c code` exits 0. A venv whose base interpreter was removed or is
    blocked fails here (its launcher exits without running Python), so it is skipped instead
    of producing an opaque launcher error later."""
    try:
        probe = subprocess.run([str(python), '-c', code], capture_output=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return probe.returncode == 0


def _has_toolkit(python):
    """True when `python` starts and its environment contains cdxml_toolkit.mcp_runtime."""
    root = Path(python).resolve().parent
    if root.name.lower() in ('scripts', 'bin'):
        root = root.parent
    patterns = ('Lib/site-packages/cdxml_toolkit/mcp_runtime', 'lib/python3*/site-packages/cdxml_toolkit/mcp_runtime')
    if any(glob.glob(str(root / pattern)) for pattern in patterns):
        return _runs(python, 'import sys', 30)
    # Editable (pip -e) installs live outside site-packages: ask the interpreter.
    return _runs(python, 'import cdxml_toolkit.mcp_runtime', 60)


def _interpreter(env_root):
    for name in ('Scripts/python.exe', 'python.exe', 'bin/python3', 'bin/python'):
        if (env_root / name).is_file():
            return env_root / name
    return None


def default_runtime_dir():
    """Shared runtime venv used by every agent's copy of the skill."""
    if os.name == 'nt':
        base = os.environ.get('LOCALAPPDATA') or str(Path.home() / 'AppData' / 'Local')
    else:
        base = os.environ.get('XDG_DATA_HOME') or str(Path.home() / '.local' / 'share')
    return Path(base) / 'chemdraw-skill' / 'venv'


def runtime_candidates():
    """Ordered runtime interpreters: CHEMDRAW_MCP_PYTHON, runtime.local.json,
    a `chemdraw-venv` beside the skill folder, the shared venv, conda env `cdxml`."""
    found = []
    explicit = os.environ.get('CHEMDRAW_MCP_PYTHON')
    if explicit:
        found.append(('CHEMDRAW_MCP_PYTHON', Path(explicit)))
    try:
        local = json.loads(LOCAL_CONFIG.read_text(encoding='utf-8')).get('runtime_python')
        if local:
            found.append(('runtime.local.json', Path(local)))
    except (OSError, ValueError, AttributeError):
        pass
    for source, env_root in (('chemdraw-venv', SKILL_ROOT.parent / 'chemdraw-venv'),
                             ('shared venv', default_runtime_dir())):
        python = _interpreter(env_root)
        if python:
            found.append((source, python))
    registry = Path.home() / '.conda' / 'environments.txt'
    if registry.is_file():
        for line in registry.read_text(encoding='utf-8', errors='ignore').splitlines():
            env_root = Path(line.strip())
            if env_root.name.lower() == 'cdxml' and _interpreter(env_root):
                found.append(('conda cdxml', _interpreter(env_root)))
    return found


def broken_venvs():
    """Venvs the runtime search looks in whose base Python is gone (``pyvenv.cfg`` ``home``).

    Such a venv is a shell: every interpreter in it fails with "No Python at ...". It is skipped,
    and named here so the user learns why instead of only that no runtime was found."""
    out = []
    for env_root in (SKILL_ROOT.parent / 'chemdraw-venv', default_runtime_dir()):
        cfg = Path(env_root) / 'pyvenv.cfg'
        try:
            lines = cfg.read_text(encoding='utf-8', errors='ignore').splitlines()
        except OSError:
            continue
        home = next((line.split('=', 1)[1].strip() for line in lines
                     if line.split('=', 1)[0].strip().lower() == 'home' and '=' in line), '')
        if home and not Path(home).is_dir():
            out.append({'venv': str(env_root), 'missing_base_python': home,
                        'fix': 'recreate the venv from an installed Python 3.10-3.13, or set CHEMDRAW_MCP_PYTHON '
                               'to an interpreter that has cdxml_toolkit installed'})
    return out


def _baseline():
    try:
        value = json.loads(BASELINE.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def install_help():
    """How to get a runtime, from a repository checkout or from the Skill folder alone."""
    python = 'Scripts\\python.exe' if os.name == 'nt' else 'bin/python'
    venv = default_runtime_dir()
    return [
        'Repository checkout: python scripts/install.py --runtime --apply '
        '(add --agent/--destination to choose where the Skill is installed).',
        f'Skill folder only: python -m venv "{venv}", then '
        f'"{venv / python}" "{Path(__file__).resolve().parent / "install_runtime.py"}" '
        '--extras publication scientific office analysis image chemscript',
        f'Repository: {_baseline().get("repository", "see runtime.json")}',
        'Or point CHEMDRAW_MCP_PYTHON at an interpreter that has the toolkit installed.',
    ]


def _ensure_runtime(argv):
    try:
        import cdxml_toolkit.mcp_runtime  # noqa: F401
        # Do not leak the loop guard into child processes (nested cdx.py calls must re-launch normally).
        os.environ.pop(REEXEC_FLAG, None)
        return
    except ImportError:
        pass
    if os.environ.get(REEXEC_FLAG):
        raise SystemExit(f'cdx.py: the selected runtime {sys.executable} cannot import cdxml_toolkit.')
    for source, python in runtime_candidates():
        if python.is_file() and _has_toolkit(python):
            env = dict(os.environ, **{REEXEC_FLAG: '1'})
            raise SystemExit(subprocess.call([str(python), str(Path(__file__).resolve()), *argv], env=env))
    searched = ['CHEMDRAW_MCP_PYTHON', str(LOCAL_CONFIG), str(SKILL_ROOT.parent / 'chemdraw-venv'),
                str(default_runtime_dir()), 'conda env "cdxml"']
    if argv[:1] == ['doctor']:
        print(json.dumps({'runtime': 'missing', 'python': sys.version.split()[0], 'searched': searched,
                          'broken_venvs': broken_venvs(), 'install': install_help(),
                          'note': 'The runtime needs a 64-bit Python 3.10-3.13; cdx.py itself runs on 3.9+.'},
                         ensure_ascii=False, indent=2))
        raise SystemExit(2)
    sys.stderr.write(
        'cdx.py: no working cdxml-toolkit runtime found.\n'
        f'Looked for: {", ".join(searched)} (candidates whose interpreter does not start are skipped).\n'
        + ''.join(f'Broken venv {b["venv"]}: its base Python {b["missing_base_python"]} no longer exists; '
                  f'{b["fix"]}.\n' for b in broken_venvs())
        + ''.join(f'- {line}\n' for line in install_help()))
    raise SystemExit(2)


def _chemscript_lib():
    """ChemScript's Python folder from a standard ChemOffice install, if any."""
    roots = {os.environ.get(k) for k in ('ProgramFiles', 'ProgramW6432', 'ProgramFiles(x86)')}
    roots |= {rf'{d}:\Program Files' for d in 'CDE'}
    for root in sorted(r for r in roots if r):
        hits = sorted(glob.glob(os.path.join(root, '*', 'ChemOffice*', 'ChemScript', 'Lib')))
        if hits:
            return hits[-1]
    return None


def _chemscript_env(env=None):
    """Environment for the ChemScript bridge subprocess, without a global PYTHONPATH."""
    env = dict(os.environ if env is None else env)
    parts = [p for p in env.get('PYTHONPATH', '').split(os.pathsep) if p]
    if not any('ChemScript' in p for p in parts):
        found = _chemscript_lib()
        if found:
            parts.append(found)
    if parts:
        env['PYTHONPATH'] = os.pathsep.join(parts)
    return env


def _worker(tool, kwargs, args=()):
    from cdxml_toolkit.mcp_runtime.mcp_server import _run_worker
    from cdxml_toolkit.mcp_runtime.tool_registry import build_registry
    spec = build_registry().get(tool)
    if spec is None:
        raise SystemExit(f'Unknown tool {tool!r}; run `cdx.py tools`. If the Skill documents it, the runtime '
                         'may be older than the Skill: `cdx.py doctor` reports runtime_matches_skill.')
    return _run_worker(tool, list(args), kwargs, timeout_seconds=spec.timeout_seconds)


def _layers(result):
    out, cur = [], result
    for _ in range(8):
        if isinstance(cur, str):
            try:
                cur = json.loads(cur)
            except ValueError:
                break
        if not isinstance(cur, dict):
            break
        out.append(cur)
        cur = cur.get('result')
    return out


def _error_id(result):
    """{'error_id': ...} when the worker logged the failure (read worker-<id>.log, see `doctor --paths`)."""
    for layer in _layers(result):
        error, meta = layer.get('error'), layer.get('metadata')
        found = (error.get('id') if isinstance(error, dict) else None) or \
            (meta.get('error_id') if isinstance(meta, dict) else None)
        if found:
            return {'error_id': found}
    return {}


def _summary(tool, result, path=None):
    layers = _layers(result)
    failed = any(x.get('ok') is False or x.get('error') for x in layers)
    errors = [x.get('error') for x in layers if x.get('error')]
    warnings = sum(len(x['warnings']) if isinstance(x.get('warnings'), list) else int(bool(x.get('warnings')))
                   for x in layers)
    out = {'ok': bool(layers) and layers[0].get('ok') is True and not failed, 'tool': tool,
           'warning_count': warnings}
    if errors:
        out['error'] = errors[-1]
    out.update(_error_id(result))
    if path:
        out['evidence'] = str(path)
    return out


def _emit(tool, result, out_path=None):
    text = json.dumps(result, ensure_ascii=False, indent=2)
    if out_path is None and len(text) <= SUMMARY_LIMIT:
        print(text)
        return 0 if _summary(tool, result)['ok'] else 1
    if out_path is None:
        root = Path(tempfile.gettempdir()) / 'chemdraw-cdx'
        root.mkdir(exist_ok=True)
        out_path = root / f'{tool}-{time.strftime("%Y%m%d-%H%M%S")}-{os.getpid()}.json'
    target = Path(out_path).resolve()
    if target.exists():
        raise SystemExit(f'Refusing to overwrite existing evidence file {target}')
    target.write_text(text, encoding='utf-8')
    summary = _summary(tool, result, target)
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0 if summary['ok'] else 1


def _load_args(ns):
    if ns.json and ns.args:
        raise SystemExit('Use either --json or --args, not both')
    # Either flag takes inline JSON, '-' for stdin, or a JSON file; agents mix them up and the intent is never unclear.
    given = (ns.args or ns.json or '{}').lstrip('\ufeff').strip()
    if given == '-':
        text = sys.stdin.read().lstrip('\ufeff')
    elif given.startswith(('{', '[')):
        text = given
    elif Path(given).is_file():
        text = Path(given).read_text(encoding='utf-8-sig')
    else:
        raise SystemExit(f"{given!r} is neither a JSON object nor an existing file; "
                         "pass inline JSON with --json '{...}' or a file with --args FILE")
    try:
        value = json.loads(text)
    except ValueError as exc:
        raise SystemExit(f'{given!r} is not valid JSON: {exc}') from None
    if not isinstance(value, dict):
        raise SystemExit('Tool arguments must be a JSON object')
    return value


# ---------------------------------------------------------------- commands
def cmd_tools(ns):
    from cdxml_toolkit.mcp_runtime.tool_registry import build_registry
    reg = build_registry()
    query = getattr(ns, 'query', None)
    if query:
        needle = query.lower()
        names = [name for name in sorted(reg) if needle in name.lower()]
    else:
        names = sorted(reg)
    if ns.detail == 'summary':
        print(f'{len(names)} tools: ' + ', '.join(names))
        return 0
    for name in names:
        spec = reg[name]
        native = ' [native lock]' if getattr(spec, 'resource_class', None) else ''
        timeout = f'{spec.timeout_seconds}s' if spec.timeout_seconds else 'default'
        print(f'{name:42s} timeout={timeout}{native}')
    print(f'-- {len(names)} tools; `cdx.py sig <tool>` prints a signature')
    return 0


def cmd_sig(ns):
    text = SIGNATURES.read_text(encoding='utf-8')
    tools = [ns.tool] if isinstance(ns.tool, str) else list(ns.tool)
    all_tools = re.findall(r'^### `([^\(`]+)\(', text, re.M)
    blocks = []
    for name in tools:
        m = re.search(rf'^### `{re.escape(name)}\(.*?(?=^### |^## |\Z)', text, re.S | re.M)
        if not m:
            needle = name.lower()
            sub_hits = [t for t in all_tools if needle in t.lower() or t.lower() in needle]
            close_hits = difflib.get_close_matches(name, all_tools, n=5, cutoff=0.5)
            suggestions = list(dict.fromkeys([*sub_hits, *close_hits]))[:6]
            hint = f' Did you mean: {", ".join(suggestions)}?' if suggestions else ''
            raise SystemExit(f'No signature for {name!r};{hint} Run `cdx.py tools`.')
        blocks.append(m.group(0).rstrip())
    print('\n\n'.join(blocks))
    return 0


def _apply_accel_flags(ns):
    if getattr(ns, 'accel', None):
        os.environ['CHEMDRAW_ACCEL'] = ns.accel


def cmd_call(ns):
    _apply_accel_flags(ns)
    return _emit(ns.tool, _worker(ns.tool, _load_args(ns)), ns.out)


def render_log_path():
    """PNGs written by `cdx.py render` and their SHA-256; only these may be replaced without --replace."""
    return default_runtime_dir().parent / 'render-log.json'


def _render_log():
    try:
        value = json.loads(render_log_path().read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def _record_render(png):
    log = _render_log()
    log.pop(str(png), None)
    log[str(png)] = _sha256(png)
    path = render_log_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_name(f'.{path.name}.{os.getpid()}')
    staged.write_text(json.dumps(dict(list(log.items())[-5000:]), indent=0), encoding='utf-8')
    os.replace(staged, path)


def cmd_render(ns):
    jobs = []
    for src in ns.files:
        source = Path(src).resolve()
        out_dir = Path(ns.out_dir).resolve() if ns.out_dir else source.parent
        jobs.append((source, out_dir, out_dir / (source.stem + '.png')))
    targets = [png for _, _, png in jobs]
    clashes = sorted({str(png) for png in targets if targets.count(png) > 1})
    if clashes:
        raise SystemExit(f'Several inputs would render to the same file: {", ".join(clashes)}; render them separately')
    status = 0
    for source, out_dir, png in jobs:
        if not source.is_file():
            status = 1
            print(json.dumps({'source': str(source), 'png': None, 'ok': False, 'error': f'{source} not found'},
                             ensure_ascii=False))
            continue
        # Replace only a PNG this command wrote and nobody changed since: next to a
        # reconstructed CDXML, the same name is often the user's source image.
        if png.exists() and not ns.replace and _render_log().get(str(png)) != _sha256(png):
            status = 1
            print(json.dumps({'source': str(source), 'png': None, 'ok': False,
                              'error': f'{png} exists and was not written by cdx.py render (it may be the source '
                                       'image); choose another folder with --out-dir, or pass --replace if it '
                                       'is safe to overwrite'}, ensure_ascii=False))
            continue
        out_dir.mkdir(parents=True, exist_ok=True)
        # The renderer refuses existing outputs: render to a fresh name, then
        # replace, so a failed render never destroys the previous PNG.
        staged = out_dir / f'.{source.stem}.{os.getpid()}.rendering.png'
        staged.unlink(missing_ok=True)
        result = _worker('render_to_png', {'output_path': str(staged)}, [str(source)])
        summary = _summary('render_to_png', result)
        ok = summary['ok'] and staged.is_file()
        if ok:
            os.replace(staged, png)
            _record_render(png)
        else:
            staged.unlink(missing_ok=True)
        status |= 0 if ok else 1
        print(json.dumps({'source': str(source), 'png': str(png) if ok else None, 'ok': ok,
                          **({} if ok else {k: summary[k] for k in ('error', 'error_id') if k in summary})},
                         ensure_ascii=False))
    return status


def build_log_path():
    """CDXML files written by `cdx.py build` and their SHA-256; only these are rebuilt in place."""
    return default_runtime_dir().parent / 'build-log.json'


def _build_log():
    try:
        value = json.loads(build_log_path().read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def _record_build(cdxml):
    log = _build_log()
    log.pop(str(cdxml), None)
    log[str(cdxml)] = _sha256(cdxml)
    path = build_log_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_name(f'.{path.name}.{os.getpid()}')
    staged.write_text(json.dumps(dict(list(log.items())[-5000:]), indent=0), encoding='utf-8')
    os.replace(staged, path)


def cmd_build(ns):
    sys.path.insert(0, str(Path(__file__).parent))
    import acs_builder
    target = Path(ns.output).resolve()
    replaced = False
    if target.exists():
        # A spec is edited and rebuilt many times: rebuild in place when the existing file is this
        # command's own, unchanged output. Anything else (a hand-edited or foreign file) is kept.
        own = target.is_file() and _build_log().get(str(target)) == _sha256(target)
        if not own and not getattr(ns, 'replace', False):
            raise SystemExit(f'Refusing to overwrite existing {target}: it was not written by cdx.py build, or was '
                             'changed since. Choose a new output name, or pass --replace if it is safe to overwrite')
        replaced = True
    staged = target.with_name(f'.{target.stem}.{os.getpid()}.building{target.suffix}')
    staged.unlink(missing_ok=True)
    try:
        acs_builder.build_from_spec(ns.spec, staged)
    except ValueError as exc:
        staged.unlink(missing_ok=True)
        raise SystemExit(f'{ns.spec} is not valid JSON: {exc}' if isinstance(exc, json.JSONDecodeError)
                         else f'{ns.spec}: {exc}') from None
    except KeyError as exc:
        staged.unlink(missing_ok=True)
        raise SystemExit(f'{ns.spec}: an object is missing {exc}') from None
    except BaseException:
        staged.unlink(missing_ok=True)
        raise
    os.replace(staged, target)       # the previous file survives a failed build
    _record_build(target)
    out = target
    if ns.render and getattr(ns, 'allow_draft', False):
        source = Path(out).resolve()
        png = source.with_suffix('.png')
        staged = source.parent / f'.{source.stem}.{os.getpid()}.rendering.png'
        staged.unlink(missing_ok=True)
        result = _worker('render_to_png', {'output_path': str(staged)}, [str(source)])
        summary = _summary('render_to_png', result)
        ok = summary['ok'] and staged.is_file()
        if ok:
            os.replace(staged, png)
            _record_render(png)
            print(json.dumps({'cdxml': str(out), 'png': str(png), 'ok': True, 'status': 'rendered'},
                             ensure_ascii=False))
        else:
            staged.unlink(missing_ok=True)
            print(json.dumps({'cdxml': str(out), 'png': None, 'ok': True, 'status': 'unrendered_draft',
                              'native_render': 'unavailable'}, ensure_ascii=False))
        return 0
    print(json.dumps({'cdxml': str(out), 'ok': True, **({'replaced': True} if replaced else {})}))
    if ns.render:
        return cmd_render(argparse.Namespace(files=[str(out)], out_dir=None, replace=False))
    return 0


DIAGRAM_OPERATIONS = ('energy_profile', 'energy_cycle', 'jablonski', 'mo_diagram', 'electron_configuration',
                      'crystal_field', 'lewis', 'unit_cell', 'flowchart', 'electrochemical_cell', 'periodic_table',
                      'huckel_mo', 'phase_diagram', 'binary_phase_diagram',
                      'pourbaix', 'latimer', 'frost', 'ellingham', 'correlation_diagram', 'walsh_diagram', 'potential_surface', 'tanabe_sugano', 'compose', 'page')
SCIENTIFIC_OPERATIONS = ('nmr', 'plot', 'tlc', 'apparatus', 'mechanism', 'stack_nmr', 'lcms_plate',
                         *DIAGRAM_OPERATIONS)


def cmd_scientific(ns):
    spec = getattr(ns, 'spec_opt', None) or getattr(ns, 'spec_pos', None)
    output = getattr(ns, 'output_opt', None) or getattr(ns, 'output_pos', None)
    if not spec or not output:
        raise SystemExit('scientific requires SPEC.json and OUTPUT')
    report_path = getattr(ns, 'report', None)
    if report_path and Path(report_path).exists():
        raise SystemExit(f'Refusing to overwrite existing {Path(report_path).resolve()}; choose a new report name')
    from cdxml_toolkit.scientific import __main__ as sci_main
    try:
        out = sci_main.run(ns.operation, spec, output)
    except (ValueError, FileExistsError) as exc:
        # A spec that contradicts itself (a transition state below its neighbours, electrons that
        # do not add up) is reported, not drawn.
        raise SystemExit(f'{spec}: {exc}') from None
    text = json.dumps(out, ensure_ascii=False, indent=2)
    if report_path:
        Path(report_path).write_text(text + '\n', encoding='utf-8')
    print(text)
    produced = out.get('output_path') if isinstance(out, dict) else None
    if getattr(ns, 'render', False) and produced and str(produced).lower().endswith('.cdxml'):
        return cmd_render(argparse.Namespace(files=[str(produced)], out_dir=None, replace=False))
    return 0


def cmd_check(ns):
    """House-rule check of saved CDXML files (settings, fonts, palette, references); no ChemDraw needed."""
    from cdxml_toolkit.cdxml_check import check_cdxml
    palette = 'profile'
    if ns.palette:
        raw = ns.palette.strip()
        if raw.lower() == 'any':
            palette = None
        elif ',' not in raw and ' ' not in raw and not raw.startswith('#'):
            palette = raw
        else:
            palette = [c for c in re.split(r'[,\s]+', raw) if c]
    sizes = [float(v) for v in re.split(r'[,\s]+', ns.allow_sizes) if v] if ns.allow_sizes else []
    profile = getattr(ns, 'profile', None) or 'acs1996'
    status = 0
    for name in ns.files:
        if not Path(name).is_file():
            print(json.dumps({'file': name, 'ok': False, 'errors': [{'code': 'not_found', 'message': f'{name} not found'}]},
                             ensure_ascii=False))
            status = 1
            continue
        try:
            result = check_cdxml(str(Path(name).resolve()), profile=profile, palette=palette, allow_sizes=sizes,
                                 ignore=ns.ignore or ())
        except ValueError as exc:
            raise SystemExit(f'check: {exc}') from None
        print(json.dumps(result, ensure_ascii=False, indent=2))
        status |= 0 if result['ok'] else 1
    return status


def cmd_validate(ns):
    """Saved-file structural validation, with optional native save-cycle and cross-reader checks."""
    from cdxml_toolkit.mcp_runtime.figure_validation import validate_figure
    source = Path(ns.source).resolve()
    if not source.is_file():
        raise SystemExit(f'validate: file not found: {source}')
    if ns.output_dir:
        out_dir = str(Path(ns.output_dir).resolve())
    else:
        base = Path(tempfile.gettempdir()) / f'{source.stem}_validation'
        candidate, idx = base, 2
        while candidate.exists():
            candidate = base.with_name(f'{base.name}_{idx}')
            idx += 1
        out_dir = str(candidate)
    try:
        result = validate_figure(
            str(source),
            out_dir,
            native=bool(ns.native),
            cross_reader=bool(ns.cross_reader),
        )
    except ValueError as exc:
        raise SystemExit(f'validate: {exc}') from None
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result.get('ok') else 1


_DRAW_SCHEMAS = {
    'scheme': {
        'entry': 'cdx.py draw brief.json out.cdxml --render',
        'schema': {
            'type': 'object',
            'required': ['species', 'steps'],
            'properties': {
                'kind': {'const': 'scheme'},
                'style': {'type': 'string', 'description': 'Preset or house style (see cdx.py styles)'},
                'layout': {'enum': ['linear', 'sequential', 'convergent', 'divergent', 'fan', 'catalytic-cycle']},
                'wrap': {'enum': ['continue', 'repeat', 'serpentine']},
                'max_width': {'type': 'number', 'default': 504},
                'title': {'type': 'string'},
                'panel_label': {'type': 'string'},
                'species': {
                    'type': 'array',
                    'items': {
                        'required': ['id'],
                        'properties': {
                            'id': {'type': 'string'},
                            'smiles': {'type': 'string'},
                            'name': {'type': 'string'},
                            'label': {'type': 'string'},
                            'caption': {'type': 'string'},
                            'color': {'type': 'string'},
                            'atom_colors': {'type': 'array'},
                            'bond_colors': {'type': 'array'},
                            'abbreviate': {'type': 'array'},
                            'orientation': {'enum': ['flip_horizontal', 'flip_vertical', 'rotate_180']},
                            'box': {'type': ['boolean', 'object']},
                            'generic_rings': {'type': 'array'},
                            'disconnections': {'type': 'array', 'description': '[{bond: [i, j], color?, style?: wavy|dashed|colored}]'},
                        },
                    },
                },
                'steps': {
                    'type': 'array',
                    'items': {
                        'required': ['substrates', 'products'],
                        'properties': {
                            'substrates': {'type': 'array', 'items': {'type': 'string'}},
                            'products': {'type': 'array', 'items': {'type': 'string'}},
                            'above': {'type': 'array'},
                            'below': {'type': 'array'},
                            'yield': {'type': 'string'},
                            'arrow': {'enum': ['solid', 'dashed', 'failed', 'reversible', 'resonance', 'retro']},
                        },
                    },
                },
                'overlays': {'type': 'array'},
            },
        },
        'example': {
            'style': 'acs_jacs',
            'species': [
                {'id': 'A', 'smiles': 'Brc1ccccc1', 'label': '1'},
                {'id': 'B', 'smiles': 'OB(O)c1ccc(C)cc1', 'label': '2'},
                {'id': 'P', 'smiles': 'Cc1ccc(-c2ccccc2)cc1', 'label': '3'},
            ],
            'steps': [
                {'substrates': ['A', 'B'], 'products': ['P'],
                 'above': ['Pd(PPh3)4 (5 mol %)'], 'below': ['K2CO3, DMF, 80 °C'], 'yield': '88%'},
            ],
        },
    },
    'scope': {
        'entry': 'cdx.py draw brief.json out_dir --render',
        'schema': {
            'type': 'object',
            'required': ['kind', 'species'],
            'properties': {
                'kind': {'const': 'scope'},
                'title': {'type': 'string', 'description': 'Pass "" to omit the top title when starting with a general reaction header'},
                'style': {'type': 'string'},
                'font_size': {'type': 'number', 'minimum': 6, 'maximum': 18, 'description': 'Override preset text size in points'},
                'bond_length': {'type': 'number', 'minimum': 8, 'maximum': 24, 'description': 'Override preset bond length in points'},
                'density': {'enum': ['standard', 'compact'], 'description': '"compact" tightens margins/padding/gaps and shrink-wraps fixed columns for journal-dense figures'},
                'core_template': {'type': 'object', 'properties': {'smiles': {'type': 'string'}, 'coords': {'type': 'array'}},
                                  'description': 'Explicit 2D unit-bond y-down scaffold template locking orientation and exit vectors'},
                'core_mirror': {'type': 'boolean', 'description': 'Horizontally mirror the core scaffold orientation across the table while preserving chirality'},
                'conditions': {'type': 'string'},
                'footnotes': {'type': 'array', 'items': {'type': 'string'}},
                'header': {'type': 'object', 'properties': {
                    'bond_scale': {'type': 'number', 'minimum': 0.5, 'maximum': 2.5},
                    'substrates': {'description': '[{smiles|name|text, label?, color?, coords?, flip_x?, flip_y?, atom_labels?, atom_colors?, bond_colors?, abbreviate?}]'},
                    'products': {'description': '[{smiles|name|text, label?, color?, coords?, flip_x?, flip_y?, atom_labels?, atom_colors?, bond_colors?, abbreviate?}]'},
                    'above': {}, 'below': {},
                }},
                'sub_schemes': {'type': 'array', 'description': '1–4 bottom synthetic-application schemes [{title?, substrates, products, alongside?, above?, below?, bond_scale?}]'},
                'columns': {'type': 'integer', 'minimum': 1, 'maximum': 10,
                            'description': '1–8 fixed columns without row_align (wide beside/secondary cells auto-span columns); with row_align, up to 10 cells per row'},
                'row_align': {'enum': ['left', 'center', 'justify']},
                'band_style': {'enum': ['rule', 'pill', 'boxed', 'overline']},
                'label_separator': {'type': 'string', 'description': 'Separator between bold compound label and inline value (default ", "; e.g. " " for Nature style)'},
                'family_layout': {'enum': ['below', 'beside'],
                                  'description': '"beside" places drawn_with family entries as a tab-aligned table to the right of the shared structure'},
                'border': {'type': ['boolean', 'string'], 'description': 'true or #RRGGBB outer rounded panel frame'},
                'fragment_colors': {'type': 'array', 'description': 'SMARTS-based synthon provenance: [{smarts, color, include_attaching_bond?}]'},
                'abbreviate': {'type': 'array', 'items': {'type': 'string'}, 'description': 'Top-level group abbreviations for all scope species (species.abbreviate > brief.abbreviate > house style; [] disables)'},
                'highlight_varying': {'type': ['boolean', 'string']},
                'highlight_attaching_bond': {'type': 'boolean', 'description': 'false keeps attaching bonds to core and header R marks black'},
                'group_colors': {'type': ['string', 'object'], 'description': '"auto" or {group: "#RRGGBB"}'},
                'fields': {'type': 'array'},
                'species': {
                    'type': 'array',
                    'items': {
                        'required': ['id'],
                        'properties': {
                            'id': {'type': 'string'}, 'smiles': {'type': 'string'}, 'name': {'type': 'string'},
                            'label': {'type': 'string'}, 'group': {'type': 'string'}, 'values': {'type': 'object'},
                            'definition': {'type': 'string', 'description': 'Supports inline {#RRGGBB:text} colour spans'},
                            'note': {'type': 'string', 'description': 'Supports *italic* and {#RRGGBB:text} spans'},
                            'secondary_of': {'type': 'string'}, 'drawn_with': {'type': 'string'},
                            'color': {'type': 'string'}, 'atom_colors': {'type': 'array'}, 'bond_colors': {'type': 'array'},
                            'abbreviate': {'type': 'array', 'items': {'type': 'string'}},
                        },
                    },
                },
            },
        },
        'example': {
            'kind': 'scope',
            'title': '',
            'columns': 4,
            'row_align': 'center',
            'band_style': 'pill',
            'highlight_varying': True,
            'group_colors': {'para substituents': '#0078B2', 'C-nucleophiles': '#D55E00'},
            'fields': [{'key': 'yield', 'label': 'Yield'}],
            'species': [
                {'id': '3a', 'smiles': 'Cc1ccc(C(=O)N)cc1', 'label': '3a',
                 'group': 'para substituents', 'values': {'yield': '88%'}},
                {'id': '3b', 'smiles': 'COc1ccc(C(=O)N)cc1', 'label': '3b',
                 'group': 'para substituents', 'values': {'yield': '91%'}},
            ],
        },
    },
    'table': {
        'entry': 'cdx.py draw brief.json out.cdxml --render',
        'schema': {
            'type': 'object',
            'required': ['kind', 'columns', 'rows'],
            'properties': {
                'kind': {'const': 'table'},
                'title': {'type': 'string'},
                'style': {'type': 'string'},
                'table_style': {'enum': ['horizontal_rules', 'grid', 'none']},
                'highlight_color': {'type': 'string', 'pattern': '^#[0-9A-Fa-f]{6}$'},
                'max_width': {'type': 'number', 'default': 504},
                'header': {'type': 'object', 'properties': {'substrates': {}, 'products': {}, 'above': {}, 'below': {}}},
                'columns': {'type': 'array', 'items': {'oneOf': [{'type': 'string'}, {'type': 'object'}]}},
                'rows': {'type': 'array', 'description': 'Objects keyed by column key (+ optional highlight: true|bold|color|shaded|boxed|#RRGGBB)'},
                'footnotes': {'type': 'array', 'items': {'type': 'string'}},
            },
        },
        'example': {
            'kind': 'table',
            'title': 'Optimization of reaction conditions',
            'columns': ['Entry', 'Base', 'Solvent', 'T (°C)', 'Yield (%)^a'],
            'rows': [
                {'Entry': '1', 'Base': 'K2CO3', 'Solvent': 'DMF', 'T (°C)': '80', 'Yield (%)^a': '62'},
                {'Entry': '2', 'Base': 'Cs2CO3', 'Solvent': '1,4-dioxane', 'T (°C)': '100',
                 'Yield (%)^a': '94^b', 'highlight': True},
            ],
            'footnotes': ['^a NMR yield.', '^b Isolated yield.'],
        },
    },
    'energy_profile': {
        'entry': 'cdx.py draw brief.json out.cdxml --render',
        'schema': {
            'type': 'object',
            'required': ['kind', 'pathways'],
            'properties': {
                'kind': {'const': 'energy_profile'},
                'variant': {'enum': ['nature_levels', 'jacs_classic', 'angew_smooth'], 'description': 'Journal energy-profile preset'},
                'style': {'type': 'string', 'description': 'Preset or house style (supplies pathway_colors, unit, level_style)'},
                'palette': {'type': 'string', 'description': 'Named semantic palette (okabe_ito, nature, acs_jacs, ...)'},
                'profile_style': {'enum': ['levels', 'smooth']},
                'axis_style': {'enum': ['arrows', 'minimal_y']},
                'connector_style': {'enum': ['auto', 'dashed', 'solid']},
                'legend_position': {'enum': ['auto', 'inside_top_right', 'inside_top_left', 'top_inline', 'outside_right', 'none']},
                'bar_thickness': {'type': 'number'},
                'zero_line': {'type': 'boolean'},
                'unit': {'type': 'string', 'description': 'kcal/mol, kJ/mol, eV'},
                'title': {'type': 'string'},
                'pathways': {
                    'type': 'array',
                    'items': {
                        'required': ['points'],
                        'properties': {
                            'label': {'type': 'string'},
                            'color': {'type': 'string'},
                            'dashed': {'type': 'boolean'},
                            'points': {'type': 'array'},
                        },
                    },
                },
                'arrows': {'type': 'array'},
            },
        },
        'example': {
            'kind': 'energy_profile',
            'palette': 'okabe_ito',
            'profile_style': 'levels',
            'unit': 'kcal/mol',
            'pathways': [
                {'label': 'Catalysed', 'points': [
                    {'id': 'R', 'label': '1', 'energy': 0.0},
                    {'id': 'TS', 'label': 'TS1', 'energy': 15.2, 'kind': 'ts'},
                    {'id': 'P', 'label': '2', 'energy': -8.4},
                ]},
            ],
        },
    },
    'mechanism': {
        'entry': 'cdx.py draw brief.json out.cdxml --render',
        'schema': {
            'type': 'object',
            'required': ['kind', 'species', 'steps'],
            'properties': {
                'kind': {'const': 'mechanism'},
                'style': {'type': 'string'},
                'show_atom_numbers': {'type': 'boolean'},
                'species': {'type': 'array'},
                'steps': {
                    'type': 'array',
                    'items': {
                        'required': ['substrates', 'products', 'moves'],
                        'properties': {
                            'substrates': {'type': 'array'}, 'products': {'type': 'array'},
                            'above': {'type': 'array'}, 'below': {'type': 'array'},
                            'arrow': {'enum': ['solid', 'dashed', 'failed', 'reversible', 'resonance']},
                            'moves': {'type': 'array', 'items': {'required': ['from', 'to']}},
                        },
                    },
                },
            },
        },
        'example': {
            'kind': 'mechanism',
            'species': [
                {'id': 'A', 'smiles': 'CC=O', 'label': '1'},
                {'id': 'OH', 'smiles': '[OH-]'},
                {'id': 'P', 'smiles': 'CC([O-])O', 'label': '2'},
            ],
            'steps': [{
                'substrates': ['A', 'OH'], 'products': ['P'], 'above': ['H2O'],
                'moves': [
                    {'from': {'species': 'OH', 'atom': 0}, 'to': {'species': 'A', 'atom': 1}},
                    {'from': {'species': 'A', 'bond': [1, 2]}, 'to': {'species': 'A', 'atom': 2}},
                ],
            }],
        },
    },
    'panels': {
        'entry': 'cdx.py draw brief.json out.cdxml --render',
        'schema': {
            'type': 'object',
            'required': ['kind', 'panels'],
            'properties': {
                'kind': {'const': 'panels'},
                'style': {'type': 'string'},
                'layout': {'enum': ['stacked', 'side_by_side']},
                'columns': {'type': 'integer', 'minimum': 1, 'maximum': 4},
                'title_style': {'enum': ['box', 'rule', 'plain']},
                'toc': {'type': 'boolean', 'description': 'Check canvas against ACS TOC 82.5 x 44.5 mm limit'},
                'max_width': {'type': 'number'},
                'panels': {'type': 'array', 'items': {'required': ['title'], 'properties': {
                    'title': {'type': 'string'}, 'accent': {'type': 'boolean'}, 'color': {'type': 'string'},
                    'brief': {'type': 'object', 'description': 'scheme, mechanism, table, or energy_profile brief'},
                    'gallery': {'type': 'array'}, 'sections': {'type': 'array'},
                }}},
                'legend': {'type': 'array'},
            },
        },
        'example': {
            'kind': 'panels',
            'layout': 'side_by_side',
            'title_style': 'rule',
            'panels': [
                {'title': '(a) Representative cores', 'gallery': [
                    {'id': 'g1', 'smiles': 'c1ccncc1', 'caption': ['pyridine']},
                ]},
                {'title': '(b) This work', 'accent': True, 'brief': {
                    'species': [{'id': 'A', 'smiles': 'CCO', 'label': '1'}, {'id': 'B', 'smiles': 'CC=O', 'label': '2'}],
                    'steps': [{'substrates': ['A'], 'products': ['B'], 'above': ['[O]']}],
                }},
            ],
        },
    },
    'build': {
        'entry': 'cdx.py build spec.json out.cdxml --render',
        'schema': {
            'type': 'object',
            'required': ['objects'],
            'properties': {
                'style': {'type': 'string'},
                'objects': {
                    'type': 'array',
                    'description': 'Typed objects placed with "at" / "from"+"to": molecule, conformer, text, arrow, curved_arrow, line, circle, box, label_box, ts_bracket, polymer_bracket, orbital, interaction, symbol',
                },
            },
        },
        'example': {
            'objects': [
                {'type': 'molecule', 'smiles': '[*:1]C(=O)O', 'at': [80, 60], 'labels': {'1': 'C10H21'}},
                {'type': 'label_box', 'at': [80, 100], 'text': 'A'},
                {'type': 'arrow', 'from': [150, 60], 'to': [220, 60]},
                {'type': 'text', 'at': [185, 48], 'text': 'H{sub:2}, Pd/C'},
            ],
        },
    },
}


def cmd_schema(ns):
    """Print the JSON schema and minimal example for a drawing kind (works without a runtime)."""
    kind = getattr(ns, 'kind', None)
    if not kind:
        payload = {
            'kinds': {k: v['entry'] for k, v in _DRAW_SCHEMAS.items()},
            'usage': 'cdx.py schema <kind>',
        }
        print(json.dumps(payload, ensure_ascii=False, indent=2))
        return 0
    if kind not in _DRAW_SCHEMAS:
        raise SystemExit(f'Unknown schema kind {kind!r}; available: {", ".join(_DRAW_SCHEMAS)}')
    print(json.dumps({'kind': kind, **_DRAW_SCHEMAS[kind]}, ensure_ascii=False, indent=2))
    return 0


def cmd_circles(ns):
    """Redraw the Kekule aromatic rings of a CDXML with circles, in a new file."""
    from cdxml_toolkit.cdxml_compose import add_ring_circles
    if not Path(ns.source).is_file():
        raise SystemExit(f'{ns.source} not found')
    if Path(ns.output).exists():
        raise SystemExit(f'Refusing to overwrite existing {Path(ns.output).resolve()}; choose a new output name')
    result = add_ring_circles(str(Path(ns.source).resolve()), ns.output,
                              fragment_ids=ns.fragment or None, ratio=ns.ratio)
    result.pop('cdxml', None)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    if ns.render and result['circles']:
        return cmd_render(argparse.Namespace(files=[str(ns.output)], out_dir=None, replace=False))
    return 0 if result['circles'] else 1


def cmd_draw(ns):
    """Brief (JSON file or '-' for stdin) -> checked CDXML through the draw_figure tool."""
    text = sys.stdin.read().lstrip('\ufeff') if ns.brief == '-' else Path(ns.brief).read_text(encoding='utf-8-sig')
    try:
        brief = json.loads(text)
    except ValueError as exc:
        raise SystemExit(f'The brief is not valid JSON: {exc}')
    if getattr(ns, 'style', None):
        if not isinstance(brief, dict):
            raise SystemExit('--style needs a brief that is a JSON object')
        brief['style'] = ns.style
    kwargs = {'brief': brief, 'render': ns.render}
    if ns.output:
        kwargs['output_path'] = ns.output
    return _emit('draw_figure', _worker('draw_figure', kwargs), ns.out)


def cmd_styles(ns):
    """List the measurement presets (ChemDraw stock style sheets) and the house styles."""
    from cdxml_toolkit.chemdraw.style_presets import list_style_presets
    from cdxml_toolkit.publication.house_styles import house_style_summary, list_house_styles, resolve_style
    if ns.preset:
        kind, value = resolve_style(ns.preset)
        print(json.dumps(value.as_dict() if kind == 'house' else value, indent=2, ensure_ascii=False))
        return 0
    presets, houses = list_style_presets(), list_house_styles()
    if ns.json:
        print(json.dumps({'presets': presets, 'house_styles': [h.as_dict() for h in houses]}, indent=2,
                         ensure_ascii=False))
        return 0
    for item in presets:
        a, fonts = item['attributes'], item['fonts']
        print(f"{item['slug']:<21} {a['BondLength']:>5} pt  {fonts['label'][0]} {a['LabelSize']} pt  "
              f"{item['sheet']}: {item['used_by']}")
    print()
    print('House styles (drawing conventions on top of a preset; cdx.py styles NAME prints the card):')
    for house in houses:
        h = house_style_summary(house)
        print(f"{h['slug']:<21} {h['kind']:<9} base {h['base_preset']:<12} {h['evidence']} evidence  "
              f"{h['display_name']}")
        if h.get('figure_types'):
            print(f"{'':<21} figures: {', '.join(h['figure_types'])}")
    if not houses:
        print('(none installed)')
    return 0


def cmd_templates(ns):
    """Discover local ChemDraw .cds/.ctp/Nicknames libraries and extract core templates."""
    from cdxml_toolkit.templates.chemdraw_library import (
        discover_chemdraw_templates,
        extract_template_structures,
        load_nickname_definition,
        template_page_to_core_template,
    )
    action = ns.action or 'list'
    if action == 'list':
        info = discover_chemdraw_templates(ns.items_dir)
        if ns.json:
            print(json.dumps(info, indent=2, ensure_ascii=False))
            return 0
        if not info['available']:
            print('ChemDraw Items directory not found on this host (set CHEMDRAW_ITEMS_DIR or install ChemDraw).')
            return 0
        print(f"ChemDraw Items: {info['items_dir']}")
        print(f"Style sheets (.cds):        {len(info['style_sheets'])}")
        print(f"Structure templates (.ctp): {len(info['structure_templates'])} "
              f"({', '.join(info['structure_templates'])})")
        print(f"Artwork templates (.ctp):   {len(info['artwork_templates'])} "
              f"({', '.join(info['artwork_templates'])})")
        print(f"Nicknames (.cdxml):         {len(info['nicknames'])}")
        return 0
    if action == 'nickname':
        if not ns.target:
            raise SystemExit('templates nickname requires NAME (e.g. cdx.py templates nickname PMB)')
        defn = load_nickname_definition(ns.target, items_dir=ns.items_dir)
        if defn is None:
            raise SystemExit(f'Nickname {ns.target!r} not found or not a single-attachment fragment.')
        smarts, expansion, left_label, right_label = defn
        print(json.dumps({
            'name': left_label,
            'smarts': smarts,
            'expansion': expansion,
            'left_label': left_label,
            'right_label': right_label,
        }, indent=2, ensure_ascii=False))
        return 0
    if action == 'inspect':
        if not ns.target:
            raise SystemExit('templates inspect requires a converted .cdxml template path')
        entries = extract_template_structures(ns.target)
        print(json.dumps({'path': str(Path(ns.target).resolve()), 'structures': entries},
                         indent=2, ensure_ascii=False))
        return 0
    if action == 'core-template':
        if not ns.target:
            raise SystemExit('templates core-template requires a converted .cdxml template path')
        tpl = template_page_to_core_template(ns.target, page_index=ns.page, fragment_index=ns.fragment)
        print(json.dumps(tpl, indent=2, ensure_ascii=False))
        return 0
    raise SystemExit(f'Unknown templates action: {action}')


def _markush_render(source, png):
    """Native render for the Markush driver, through the worker (native lock, timeout)."""
    result = _worker('render_to_png', {'output_path': str(png)}, [str(source)])
    return _summary('render_to_png', result)['ok'] and Path(png).is_file()


def cmd_markush(ns):
    if ns.action == 'validate':
        return _emit('markush_validate', _worker('markush_validate', {'spec_path': ns.workdir}),
                     getattr(ns, 'out', None))
    if ns.action == 'compile':
        out_dir = getattr(ns, 'output_dir', None) or ns.task
        if not out_dir:
            raise SystemExit('compile needs OUTPUT_DIR (positional or --output-dir)')
        kwargs = {'spec_path': ns.workdir, 'output_dir': out_dir,
                  'render': not getattr(ns, 'no_render', False)}
        if getattr(ns, 'layout', None):
            kwargs['layout_path'] = ns.layout
        return _emit('markush_compile', _worker('markush_compile', kwargs), getattr(ns, 'out', None))
    if ns.action == 'enumerate':
        kwargs = {'spec_path': ns.workdir, 'count': getattr(ns, 'count', 5), 'seed': getattr(ns, 'seed', 0)}
        return _emit('markush_enumerate', _worker('markush_enumerate', kwargs), getattr(ns, 'out', None))
    if ns.action == 'detect':
        out_dir = getattr(ns, 'output_dir', None) or ns.task
        if not out_dir:
            raise SystemExit('detect needs OUTPUT_DIR (positional or --output-dir)')
        return _emit('markush_detect', _worker('markush_detect', {'image_path': ns.workdir, 'output_dir': out_dir}),
                     getattr(ns, 'out', None))
    # Plain checks first: the workflow needs the runtime's optional image packages.
    if ns.action == 'init':
        if not ns.image:
            raise SystemExit('init needs --image')
        for given in filter(None, (ns.image, ns.text)):  # before the folder is created
            if not Path(given).is_file():
                raise SystemExit(f'{given} not found')
    elif not (Path(ns.workdir) / 'state.json').is_file():
        raise SystemExit(f'No Markush run in {ns.workdir}; start one with: cdx.py markush init WORKDIR --image IMAGE')
    try:
        from cdxml_toolkit.markush import workflow
    except ImportError as exc:
        raise SystemExit(f'cdx.py markush needs the image extra ({exc.name} is missing). '
                         f'Rebuild the runtime: {install_help()[0]}') from None
    if ns.action == 'init':
        crop = [int(v) for v in ns.crop] if ns.crop else None
        out = workflow.init(ns.workdir, ns.image, text=ns.text, crop=crop, reuse=ns.reuse)
    elif ns.action == 'next':
        out = workflow.next_task(ns.workdir, renderer=_markush_render)
    elif ns.action == 'submit':
        if not (ns.task and ns.answer):
            raise SystemExit('submit needs TASK and ANSWER.json')
        out = workflow.submit(ns.workdir, ns.task, ns.answer, renderer=_markush_render)
    else:
        out = workflow.status(ns.workdir)
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0 if out.get('accepted', True) else 1


def cmd_chemscript_info(ns):
    from cdxml_toolkit.mcp_runtime.resource_lock import native_resource_lock
    with native_resource_lock('chemdraw_com', ns.timeout):
        proc = subprocess.run([sys.executable, '-m', 'cdxml_toolkit.chemdraw.chemscript_bridge', 'info', ns.source],
                              capture_output=True, text=True, timeout=ns.timeout, env=_chemscript_env())
    sys.stdout.write(proc.stdout)
    sys.stderr.write(proc.stderr)
    return proc.returncode


def cmd_decimer(ns):
    """Alias of `cdx.py ocsr IMAGE --engines decimer-api`."""
    return cmd_ocsr(argparse.Namespace(
        image=ns.image, engines='decimer-api', hand_drawn=ns.hand_drawn, preflight=ns.preflight, no_upload=False,
        timeout=ns.timeout, out=ns.out, accel=None))


def runtime_paths():
    from cdxml_toolkit.mcp_runtime import official_overrides, resource_lock, tool_worker
    base = os.environ.get('LOCALAPPDATA') or os.environ.get('TEMP') or str(Path.home())
    # The runtime names its folder (~/Library/Logs/chemdraw-skill on macOS); runtimes before
    # that used <base>/chemdraw-skill/logs, older ones <base>/<client>/chemdraw-mcp/logs.
    current = str(tool_worker.worker_log_dir()) if hasattr(tool_worker, 'worker_log_dir') \
        else os.path.join(base, 'chemdraw-skill', 'logs')
    logs = sorted({*glob.glob(current), *glob.glob(os.path.join(base, 'chemdraw-skill', 'logs')),
                   *glob.glob(os.path.join(base, '*', 'chemdraw-mcp', 'logs'))})
    native_lock = resource_lock.CHEMDRAW_COM_MUTEX if os.name == 'nt' else str(resource_lock.CHEMDRAW_LOCK_FILE)
    return {'python': sys.executable, 'skill_root': str(SKILL_ROOT),
            'worker_logs': logs or current + ' (created on first worker failure)',
            'native_lock': native_lock,
            'native_temp': os.environ.get('CHEMDRAW_NATIVE_TEMP') or str(official_overrides._TEMP_OUTPUT),
            'chemscript_pythonpath': _chemscript_env().get('PYTHONPATH')}


def _check_installation():
    sys.path.insert(0, str(Path(__file__).parent))
    import check_installation
    return check_installation


def checkout_toolkit():
    """`<repo>/toolkit/cdxml_toolkit` when this Skill is the skill/chemdraw folder of a checkout."""
    package = SKILL_ROOT.parent.parent / 'toolkit' / 'cdxml_toolkit'
    return package if SKILL_ROOT.parent.name == 'skill' and package.is_dir() else None


def expected_fingerprint():
    """Toolkit this Skill documents: the checkout's toolkit/ source, else the one pinned in runtime.json."""
    package = checkout_toolkit()
    if package:
        return _check_installation().toolkit_fingerprint(package)
    return _baseline().get('toolkit_fingerprint')


def runtime_fingerprint():
    import cdxml_toolkit
    return _check_installation().toolkit_fingerprint(Path(cdxml_toolkit.__file__).resolve().parent)


def runtime_hint():
    return ('The runtime was built from another toolkit revision than this Skill documents, so tools may be '
            'missing or behave differently. Rebuild it: ' + ' | '.join(install_help()[:2]))


def _signatures_current():
    from cdxml_toolkit.mcp_runtime import generate_reference
    return normalize_signatures(generate_reference.render_reference()) == \
        normalize_signatures(SIGNATURES.read_text(encoding='utf-8'))


def normalize_signatures(text):
    text = re.sub(r'^(Distribution|Profile): .*\n', '', text, flags=re.M)
    return '\n'.join(line.strip() for line in text.splitlines() if line.strip())


def cmd_regen_signatures(ns):
    # Regenerating from a stale runtime would roll the committed reference back to its tool set.
    if runtime_fingerprint() != expected_fingerprint():
        raise SystemExit('cdx.py: refusing to regenerate signatures. ' + runtime_hint())
    write_signatures()
    print(SIGNATURES)
    package = checkout_toolkit()
    if package:  # keep runtime.json's fingerprint in step with the toolkit source it pins
        baseline = _baseline()
        baseline['toolkit_fingerprint'] = expected_fingerprint()
        BASELINE.write_bytes((json.dumps(baseline, indent=2) + '\n').encode('utf-8'))
        print(BASELINE)
    return 0


def write_signatures():
    from cdxml_toolkit.mcp_runtime import generate_reference
    text = generate_reference.render_reference()
    text = re.sub(r'^Profile: .*$', 'Profile: `full (default)`', text, count=1, flags=re.M)
    SIGNATURES.write_bytes(text.encode('utf-8').replace(b'\r\n', b'\n'))
    write_engine_tables()


def write_engine_tables():
    """The engine and bundle tables of engines.md, from the engine registry."""
    from cdxml_toolkit.engines import table
    ENGINES_REFERENCE.write_bytes(table.render(ENGINES_REFERENCE.read_text(encoding='utf-8')).encode('utf-8'))


def _catalog_pages():
    from cdxml_toolkit.catalog import render
    return render.render_all()


def _generated_shards():
    inventory = REFERENCES / 'inventory'
    if not inventory.is_dir():
        return []
    return sorted(f'inventory/{path.name}' for path in inventory.glob('*.md') if path.name.startswith(CATALOG_SHARDS))


def catalog_stale():
    """Names of generated interface pages that differ from the catalogs, are missing, or are left over."""
    pages = _catalog_pages()
    stale = []
    for name, text in pages.items():
        path = REFERENCES / name
        if not path.is_file() or path.read_bytes().decode('utf-8').replace('\r\n', '\n') != text:
            stale.append(name)
    stale += [name for name in _generated_shards() if name not in pages]
    return stale


def write_catalog():
    """Write the generated interface pages (LF) and drop shards the catalogs no longer produce."""
    pages = _catalog_pages()
    for name in _generated_shards():
        if name not in pages:
            (REFERENCES / name).unlink()
    for name, text in pages.items():
        path = REFERENCES / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(text.encode('utf-8'))
    return list(pages)


def cmd_regen_catalog(ns):
    # Same guard as regen-signatures: a stale runtime would write pages for another toolkit revision.
    if runtime_fingerprint() != expected_fingerprint():
        raise SystemExit('cdx.py: refusing to regenerate the interface catalog. ' + runtime_hint())
    if ns.check:
        stale = catalog_stale()
        print(json.dumps({'catalog_current': not stale, 'stale': stale}, indent=2))
        return 1 if stale else 0
    for name in write_catalog():
        print(REFERENCES / name)
    return 0


def _probe_healthy(ns, layers, inner, caps):
    if not (ns.native or ns.office or ns.chemscript):
        return True
    if any(x.get('ok') is False for x in layers):
        return False
    probes = (inner.get('outputs') or {}).get('probes') or {}
    checks = []
    if ns.native:
        checks.append(('native', ('native_probe', 'native_render', 'chemdraw')))
    if ns.office:
        checks.append(('office', ('office_probe', 'office')))
    if ns.chemscript:
        checks.append(('chemscript', ('chemscript_probe', 'chemscript')))
    for probe_key, cap_keys in checks:
        p = probes.get(probe_key)
        if isinstance(p, dict) and (p.get('ok') is False or p.get('status') in ('failed', 'unavailable', 'missing', 'error')):
            return False
        present = [caps[k] for k in cap_keys if k in caps]
        for item in present:
            status = item.get('status') if isinstance(item, dict) else item
            if status not in ('available', 'ok', True):
                return False
            if isinstance(item, dict):
                sub = item.get('probe')
                if item.get('ok') is False or (isinstance(sub, dict) and sub.get('ok') is False):
                    return False
    return True


def cmd_doctor(ns):
    import importlib.metadata as md
    import importlib.util
    baseline = _baseline()
    # The Skill and its toolkit are released together under one version tag.
    report = {'skill_version': baseline.get('toolkit_version'), 'toolkit': md.version('cdxml-toolkit-community'),
              'runtime_source': baseline.get('ref') or (baseline.get('commit') or '')[:12] or None,
              'python': sys.version.split()[0], 'runtime': sys.executable}
    report['extras'] = {k: [m for m in v if importlib.util.find_spec(m.split('.')[0]) is None] or 'ok'
                        for k, v in EXTRAS.items()}
    if ns.paths:
        report['paths'] = runtime_paths()
    expected = expected_fingerprint()
    report['runtime_matches_skill'] = None if expected is None else runtime_fingerprint() == expected
    if report['runtime_matches_skill'] is False:
        report['runtime_hint'] = runtime_hint()
    report['signatures_current'] = _signatures_current()
    report['catalog_current'] = not catalog_stale()
    check_installation = _check_installation()
    if (SKILL_ROOT / check_installation.MANIFEST).is_file():
        inst = check_installation.check_manifest(SKILL_ROOT)
        report['installation'] = 'ok' if inst['ok'] else {k: inst[k] for k in ('missing', 'modified', 'extra')}
    else:
        report['installation'] = 'no manifest (source checkout, or installed without the installer)'
    diag = _worker('diagnose_runtime', {'run_native_probe': ns.native, 'run_office_probe': ns.office,
                                        'run_chemscript_probe': ns.chemscript})
    layers = _layers(diag)
    inner = layers[-1] if layers else {}
    outputs = inner.get('outputs') or {}
    caps = outputs.get('capabilities') or {}
    report['capabilities'] = {k: (v.get('status') if isinstance(v, dict) else v) for k, v in caps.items()}
    if isinstance(outputs.get('passive_capabilities'), dict):  # the runtime's own reading, never guessed here
        report['passive_capabilities'] = outputs['passive_capabilities']
    report['warnings'] = inner.get('warnings') or []
    if ns.full:
        report['diagnose_runtime'] = inner
    print(json.dumps(report, ensure_ascii=False, indent=2))
    healthy = report['signatures_current'] and report['catalog_current'] \
        and not isinstance(report['installation'], dict) \
        and report['runtime_matches_skill'] is not False \
        and _probe_healthy(ns, layers, inner, caps)
    return 0 if healthy else 1


def _sha256(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _open_in_chemdraw(path):
    """Show one file to the user in ChemDraw (they asked to edit it, so a window is expected)."""
    if sys.platform == 'darwin':
        return subprocess.run(['open', '-a', 'ChemDraw', str(path)], capture_output=True).returncode == 0
    if sys.platform == 'win32':
        os.startfile(str(path))  # noqa: S606 - ChemDraw is the .cdxml handler
        return True
    return False


def _office_edit_start(ns):
    document = Path(ns.target).resolve()
    workdir = Path(ns.workdir or document.with_name(document.stem + '_chemdraw_edit')).resolve()
    if workdir.exists():
        raise SystemExit(f'Refusing to reuse existing edit folder {workdir}; pass --workdir')
    # Inspect into a scratch folder: the edit folder is made only once an object is chosen,
    # so listing the objects or a wrong --object leaves nothing that blocks the rerun.
    with tempfile.TemporaryDirectory(prefix='cdx-office-edit-') as scratch:
        inspection = Path(scratch) / 'inspection'
        result = _worker('inspect_chemdraw_objects_in_office',
                         {'input_path': str(document), 'output_dir': str(inspection), 'render_previews': False})
        if not _summary('inspect_chemdraw_objects_in_office', result)['ok']:
            return _emit('inspect_chemdraw_objects_in_office', result)
        manifest = json.loads((inspection / 'manifest.json').read_text(encoding='utf-8'))
        objects = manifest['objects']
        listing = [{'object': item['ordinal'], 'host': item['host'], 'shape': item.get('shape_name')}
                   for item in objects]
        if ns.object is None and len(objects) > 1:
            print(json.dumps({'ok': False, 'error': 'choose one object with --object N', 'objects': listing},
                             ensure_ascii=False, indent=2))
            return 2
        number = 1 if ns.object is None else ns.object
        chosen = next((item for item in objects if item['ordinal'] == number), None)
        if chosen is None:
            raise SystemExit(f'No ChemDraw object {number}; the document has {len(objects)} (numbered from 1)')
        workdir.parent.mkdir(parents=True, exist_ok=True)
        shutil.copytree(inspection, workdir / 'inspection')
    cdxml = workdir / f'object_{number:03d}.cdxml'
    cdxml.write_bytes((workdir / 'inspection' / chosen['cdxml']).read_bytes())
    (workdir / 'replacements.json').write_text(json.dumps({
        'schema_version': 1, 'source_sha256': manifest['source_sha256'],
        'replacements': [{'object_id': chosen['object_id'], 'replacement_cdxml': cdxml.name}],
    }, indent=2), encoding='utf-8')
    (workdir / 'session.json').write_text(json.dumps({
        'document': str(document), 'object': number, 'object_id': chosen['object_id'],
        'cdxml': cdxml.name, 'cdxml_sha256': _sha256(cdxml),
    }, indent=2), encoding='utf-8')
    opened = False if ns.no_open else _open_in_chemdraw(cdxml)
    print(json.dumps({'ok': True, 'workdir': str(workdir), 'cdxml': str(cdxml), 'object': number,
                      'opened_in_chemdraw': opened,
                      'next': f'edit and save {cdxml.name} in ChemDraw, then: cdx.py office-edit --finish "{workdir}"'},
                     ensure_ascii=False, indent=2))
    return 0


def _office_edit_finish(ns):
    target = Path(ns.target).resolve()
    if target.is_dir():
        workdir = Path(ns.workdir).resolve() if ns.workdir else target
    else:  # the document: its edit folder is --workdir or the default one
        workdir = Path(ns.workdir or target.with_name(target.stem + '_chemdraw_edit')).resolve()
    if not (workdir / 'session.json').is_file():
        print(json.dumps({'ok': False, 'error': f'No office-edit session in {workdir}; start one with '
                          f'cdx.py office-edit DOCUMENT, or pass its folder with --workdir'},
                         ensure_ascii=False, indent=2))
        return 2
    session = json.loads((workdir / 'session.json').read_text(encoding='utf-8'))
    cdxml = workdir / session['cdxml']
    deadline = time.monotonic() + max(0, ns.wait)
    while True:
        try:
            saved = _sha256(cdxml) != session['cdxml_sha256']
            age = time.time() - cdxml.stat().st_mtime
        except OSError:  # ChemDraw replaces the file while saving
            saved, age = False, 0
        if saved and age >= 2:
            break
        if saved:  # a save just landed: let it settle, whatever --wait says
            deadline = max(deadline, time.monotonic() + 2 - age)
        if time.monotonic() >= deadline:
            print(json.dumps({'ok': False, 'error': f'{cdxml.name} has not been saved since the edit started',
                              'cdxml': str(cdxml)}, ensure_ascii=False, indent=2))
            return 1
        time.sleep(1)
    args = {'input_path': session['document'], 'replacements_manifest': str(workdir / 'replacements.json'),
            'render_pdf_preview': ns.pdf, 'resize_frames': True}
    if ns.output:
        args['output_path'] = str(Path(ns.output).resolve())
    return _emit('replace_chemdraw_objects_in_office', _worker('replace_chemdraw_objects_in_office', args))


def cmd_office_edit(ns):
    """Edit one ChemDraw object of a PPTX/DOCX in ChemDraw and write it back to a new copy.

    Stands in for double-click editing, which Office for macOS does not offer for
    ChemDraw objects: the frame grows or shrinks with the drawing, the source is kept.
    """
    return _office_edit_finish(ns) if ns.finish else _office_edit_start(ns)


def cmd_py(ns):
    """Run the toolkit runtime's interpreter, e.g. `cdx.py py -m cdxml_toolkit.scientific ...`."""
    return subprocess.call([sys.executable, *ns.rest], env=_chemscript_env())


def cmd_calc(ns):
    """Run ChemDraw's own stoichiometry grid (Structure > Analyze Stoichiometry) on a reaction.

    Writes the grid into a copy, opens it in ChemDraw for editing and prints the grid as JSON;
    `--read FILE` reads the numbers back after the user has edited and saved.
    """
    return subprocess.call([sys.executable, '-m', 'cdxml_toolkit.chemdraw.stoichiometry_grid', *ns.rest],
                           env=_chemscript_env())


def cmd_install_mappers(ns):
    """Install RXNMapper / LocalMapper, each in its own environment beside the runtime (several hundred MB).

    map_reaction_atoms works without them (built-in substructure method); with them, method auto
    prefers the learned mappers. The weights ship inside the packages, so mapping stays local.
    """
    return subprocess.call([sys.executable, '-m', 'cdxml_toolkit.mapping_backends', *ns.rest], env=_chemscript_env())


def cmd_engines(ns):
    """Which optional engines are installed and how much disk each uses; `--recommend NEED` says what to install."""
    if ns.recommend:
        flags = ['--recommend', ns.recommend]
    else:
        flags = ['--status', *(['--sizes'] if ns.sizes else [])]
    return subprocess.call([sys.executable, '-m', 'cdxml_toolkit.engines', *flags], env=_chemscript_env())


def cmd_stop_daemons(ns):
    """Stop the warm resident engine workers (they also end on their own after CHEMDRAW_ACCEL_IDLE seconds)."""
    return subprocess.call([sys.executable, '-m', 'cdxml_toolkit.engines', '--stop-daemons'], env=_chemscript_env())


def cmd_remove_engines(ns):
    """Delete installed engines (a dry run unless --yes)."""
    return subprocess.call([sys.executable, '-m', 'cdxml_toolkit.engines', '--remove', *ns.rest], env=_chemscript_env())


def cmd_install_engines(ns):
    """Install optional engines, each in its own environment (hundreds of MB to a few GB with weights)."""
    return subprocess.call([sys.executable, '-m', 'cdxml_toolkit.engines', *ns.rest], env=_chemscript_env())


def _local_ocsr_engines():
    """The installed local OCSR engines, from the runtime's engine listing."""
    for layer in _layers(_worker('list_engines', {})):
        if isinstance(layer.get('engines'), dict):
            return [name for name, engine in layer['engines'].items()
                    if engine.get('task') == 'ocsr' and engine.get('kind') != 'remote' and engine.get('available')]
    return []


def cmd_ocsr(ns):
    _apply_accel_flags(ns)
    if ns.engines is None and ns.no_upload:  # the default engine is the remote one, which --no-upload forbids
        installed = _local_ocsr_engines()
        raise SystemExit('no local engine selected, use --engines ' + (','.join(installed[:2]) or 'molscribe,...') +
                         ' (installed: ' + (', '.join(installed) or 'none; install one with `cdx.py install-engines '
                                                                   'molscribe`') + ')')
    ns.engines = ns.engines or 'decimer-api'
    kwargs = {'image_path': str(Path(ns.image).resolve()), 'engines': ns.engines, 'hand_drawn': ns.hand_drawn,
              'confirm_upload': not (ns.preflight or ns.no_upload), 'timeout_seconds': ns.timeout}
    return _emit('recognize_structure', _worker('recognize_structure', kwargs), ns.out)


PREDICT = {  # task: (tool, the argument SMILES fills, a working example)
    'products': ('predict_products', 'reactants', 'cdx.py predict products "CCO.CC(=O)O"'),
    'retro': ('predict_retrosynthesis', 'product', 'cdx.py predict retro "CC(=O)Oc1ccccc1C(=O)O"'),
    'nmr': ('predict_nmr', 'smiles', 'cdx.py predict nmr "CCOC(C)=O"'),
    'conditions': ('predict_conditions', 'reactants',
                   'cdx.py predict conditions "CCO.CC(=O)O" --products "CCOC(C)=O"'),
}


def _parse_shift_list(raw):
    if raw is None:
        return None
    if isinstance(raw, list):
        tokens = []
        for item in raw:
            tokens.extend(re.split(r'[\s,]+', str(item).strip('[] ')))
        return [float(t) for t in tokens if t]
    text = str(raw).strip()
    if text.startswith('['):
        return [float(x) for x in json.loads(text)]
    return [float(t) for t in re.split(r'[\s,]+', text) if t]


def cmd_predict(ns):
    _apply_accel_flags(ns)
    tool, field, example = PREDICT[ns.task]
    if ns.products and ns.task != 'conditions':
        raise SystemExit('--products belongs to `cdx.py predict conditions`')
    nmr_only = any(getattr(ns, attr, None) is not None for attr in (
        'solvent', 'nucleus', 'experimental_1h', 'experimental_13c', 'output_csv'))
    if nmr_only and ns.task != 'nmr':
        raise SystemExit('--solvent, --nucleus, --experimental-1h, --experimental-13c, and --output-csv belong to `cdx.py predict nmr`')
    kwargs = _load_args(ns)
    if ns.smiles:
        kwargs[field] = ns.smiles
    if ns.products:
        kwargs['products'] = ns.products
    if ns.engine:
        kwargs['engine'] = ns.engine
    if getattr(ns, 'solvent', None):
        kwargs['solvent'] = ns.solvent
    if getattr(ns, 'nucleus', None):
        kwargs['nucleus'] = ns.nucleus
    if getattr(ns, 'experimental_1h', None) is not None:
        kwargs['experimental_1h'] = _parse_shift_list(ns.experimental_1h)
    if getattr(ns, 'experimental_13c', None) is not None:
        kwargs['experimental_13c'] = _parse_shift_list(ns.experimental_13c)
    if getattr(ns, 'output_csv', None):
        kwargs['output_path'] = ns.output_csv
    if not kwargs.get(field) or (ns.task == 'conditions' and not kwargs.get('products')):
        raise SystemExit(f'Say which molecules to predict for, for example: {example}')
    return _emit(tool, _worker(tool, kwargs), getattr(ns, 'out', None))


def _tolerant_console():
    """Let reports reach a console whose code page lacks some of their characters.

    A Chinese Windows console encodes GBK, which has no true minus sign; printing a report
    then raised UnicodeEncodeError after the drawing was written. Characters the console
    cannot encode are written as \\uXXXX escapes instead, which keeps JSON output valid.
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors='backslashreplace')
        except (AttributeError, ValueError, OSError):
            pass


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    _tolerant_console()
    # `sig` and `schema` are static: both work before a runtime exists.
    if argv[:1] not in (['sig'], ['schema'], ['-h'], ['--help'], []):
        _ensure_runtime(argv)
    if argv[:1] == ['py']:  # pass everything through untouched (argparse would eat -m/-c)
        return cmd_py(argparse.Namespace(rest=argv[1:]))
    if argv[:1] == ['calc']:  # the grid module's own parser handles every flag, including -h
        return cmd_calc(argparse.Namespace(rest=argv[1:]))
    if argv[:1] == ['install-engines']:  # flags such as --status or --task may come first
        return cmd_install_engines(argparse.Namespace(rest=argv[1:]))
    if argv[:1] == ['remove-engines']:
        return cmd_remove_engines(argparse.Namespace(rest=argv[1:]))
    if argv[:1] == ['install-mappers']:  # likewise: `--status` or `--dry-run` may come first
        return cmd_install_mappers(argparse.Namespace(rest=argv[1:]))
    p = argparse.ArgumentParser(prog='cdx.py', description=__doc__.split('\n')[0])
    sub = p.add_subparsers(dest='cmd', required=True, metavar='command')
    s = sub.add_parser('tools', help='list registered tools')
    s.add_argument('query', nargs='?', default=None, help='case-insensitive substring filter')
    s.add_argument('--detail', choices=['full', 'summary'], default='full')
    s.set_defaults(fn=cmd_tools)
    s = sub.add_parser('sig', help='print one or more tool signatures')
    s.add_argument('tool', nargs='+')
    s.set_defaults(fn=cmd_sig)
    s = sub.add_parser('call', help='run any tool through the isolated worker')
    s.add_argument('tool')
    s.add_argument('--json', help='keyword arguments as a JSON object string')
    s.add_argument('--args', help='keyword arguments in a JSON file (or - for stdin)')
    s.add_argument('--out', help='new evidence file for the full result')
    s.add_argument('--accel', choices=['auto', 'on', 'off'],
                   help='warm resident engine workers: auto (default; batches and multi-step searches), on, off')
    s.set_defaults(fn=cmd_call)
    s = sub.add_parser('render', help='native 300 dpi PNG next to each CDXML (replaces only its own earlier render)')
    s.add_argument('files', nargs='+')
    s.add_argument('--out-dir')
    s.add_argument('--replace', action='store_true', help='also replace a same-named PNG this command did not write')
    s.set_defaults(fn=cmd_render)
    s = sub.add_parser('build', help='ACS Document 1996 (or a "style" preset) CDXML from a JSON spec (acs_builder); '
                                     'rebuilds its own earlier output in place')
    s.add_argument('spec')
    s.add_argument('output')
    s.add_argument('--render', action='store_true')
    s.add_argument('--replace', action='store_true',
                   help='also replace an existing output this command did not write (its own earlier, unchanged '
                        'output is rebuilt in place without this)')
    s.add_argument('--allow-draft', action='store_true',
                   help='succeed with unrendered_draft status when native ChemDraw rendering is unavailable')
    s.set_defaults(fn=cmd_build)
    s = sub.add_parser('scientific', help='scientific figure, spectrum or diagram workflow: '
                                          'cdx.py scientific <nmr|plot|tlc|apparatus|mechanism|stack_nmr|lcms_plate|'
                                          'energy_profile|mo_diagram|lewis|unit_cell|flowchart|...> SPEC.json OUTPUT')
    s.add_argument('operation', choices=list(SCIENTIFIC_OPERATIONS))
    s.add_argument('spec_pos', nargs='?', metavar='SPEC.json')
    s.add_argument('output_pos', nargs='?', metavar='OUTPUT')
    s.add_argument('--spec', dest='spec_opt')
    s.add_argument('--output', dest='output_opt')
    s.add_argument('--render', action='store_true', help='also render a native PNG of a .cdxml output')
    s.add_argument('--report', help='also save the JSON report to this new file')
    s.set_defaults(fn=cmd_scientific)
    s = sub.add_parser('check', help='house-rule check of saved CDXML: settings, fonts, text sizes, palette, '
                                     'bond length, references (no ChemDraw needed; does not judge chemistry)')
    s.add_argument('files', nargs='+')
    s.add_argument('--profile', default='acs1996',
                   help='acs1996 (default), a measurement preset (wiley, nature, rsc, ...), or a house style (acs_jacs, ...)')
    s.add_argument('--palette', help='allowed colours as #RRGGBB,#RRGGBB,..., a named palette (okabe_ito, nature, acs_jacs, ...), '
                                     'or "any" (default: the profile palette)')
    s.add_argument('--allow-sizes', help='text sizes accepted besides the profile size, e.g. "8,6"')
    s.add_argument('--ignore', action='append', metavar='CODE',
                   help='skip one issue code (repeatable), e.g. bond_length for a Newman projection')
    s.set_defaults(fn=cmd_check)
    s = sub.add_parser('validate', help='saved-file structural validation, with optional native save-cycle and '
                                        'cross-reader checks: cdx.py validate FILE.cdxml [--output-dir DIR] [--native] [--cross-reader]')
    s.add_argument('source', help='saved .cdxml file to validate')
    s.add_argument('--output-dir', help='new diagnostic folder (default: fresh folder in temp)')
    s.add_argument('--native', action='store_true', help='also run CDXML -> CDX -> CDXML native save-cycle check')
    s.add_argument('--cross-reader', action='store_true', help='also compare saved fragments across ChemScript and RDKit (requires --native)')
    s.set_defaults(fn=cmd_validate)
    s = sub.add_parser('schema', help='print the JSON schema and minimal working example for a drawing kind: '
                                      'cdx.py schema [scheme|scope|mechanism|panels|table|build]')
    s.add_argument('kind', nargs='?', help='drawing kind (omit to list all kinds)')
    s.set_defaults(fn=cmd_schema)
    s = sub.add_parser('circles', help='redraw Kekule aromatic rings with circles: cdx.py circles IN.cdxml OUT.cdxml')
    s.add_argument('source')
    s.add_argument('output')
    s.add_argument('--fragment', action='append', help='only this fragment id (repeatable)')
    s.add_argument('--ratio', type=float, default=0.62, help='circle radius as a fraction of the ring inradius')
    s.add_argument('--render', action='store_true')
    s.set_defaults(fn=cmd_circles)
    s = sub.add_parser('draw', help='checked reaction scheme, scope panel or mechanism from a brief (JSON file or -): '
                                    'cdx.py draw BRIEF [OUTPUT] [--render]')
    s.add_argument('brief')
    s.add_argument('output', nargs='?', help='new .cdxml path, or a new folder for kind "scope" '
                                              '(default: a fresh name in the temp folder)')
    s.add_argument('--render', action='store_true', help='also render a native PNG')
    s.add_argument('--style', metavar='STYLE', help='measurement preset or house style '
                                                   '(overrides the brief; see cdx.py styles)')
    s.add_argument('--out', help='new evidence file for the full report')
    s.set_defaults(fn=cmd_draw)
    s = sub.add_parser('styles', help='list the measurement presets (ChemDraw stock style sheets) and the '
                                    'house styles of journals and research groups')
    s.add_argument('preset', nargs='?', help='print one preset or house-style card as JSON')
    s.add_argument('--json', action='store_true', help='print all presets and house styles as JSON')
    s.set_defaults(fn=cmd_styles)
    s = sub.add_parser('templates', help='discover local ChemDraw .cds/.ctp/Nicknames templates and extract '
                                       'core_template scaffolds: cdx.py templates [list|nickname|inspect|core-template]')
    s.add_argument('action', nargs='?', default='list',
                   choices=['list', 'nickname', 'inspect', 'core-template'])
    s.add_argument('target', nargs='?', help='nickname name or converted .cdxml template path')
    s.add_argument('--page', type=int, default=0, help='0-based page index for core-template')
    s.add_argument('--fragment', type=int, default=0, help='0-based fragment index for core-template')
    s.add_argument('--items-dir', help='override local ChemDraw Items directory')
    s.add_argument('--json', action='store_true', help='print JSON output')
    s.set_defaults(fn=cmd_templates)
    s = sub.add_parser('chemscript-info')  # maintainer/diagnostic: ChemScript reading of a saved file
    s.add_argument('source')
    s.add_argument('--timeout', type=int, default=120)
    s.set_defaults(fn=cmd_chemscript_info)
    s = sub.add_parser('decimer', help='alias of: ocsr IMAGE --engines decimer-api (the built-in DECIMER endpoint)')
    s.add_argument('image')
    s.add_argument('--hand-drawn', action='store_true')
    s.add_argument('--preflight', action='store_true', help='no upload; print size/sha256/origin only')
    s.add_argument('--timeout', type=int, default=120)
    s.add_argument('--out', help='new JSON file for the raw recognition result')
    s.set_defaults(fn=cmd_decimer)
    s = sub.add_parser('ocsr', help='recognize one structure image with several engines and compare them: '
                                    'cdx.py ocsr image.png --engines molscribe,molnextr,molvec|all (predictions, '
                                    'never picked silently; decimer-api uploads, --no-upload keeps it local)')
    s.add_argument('image')
    s.add_argument('--engines', help='default decimer-api (with --no-upload there is no default: name local engines)')
    s.add_argument('--hand-drawn', action='store_true')
    s.add_argument('--preflight', action='store_true', help='no upload; the remote engine only reports what it would send')
    s.add_argument('--no-upload', action='store_true', help='never use a remote engine')
    s.add_argument('--timeout', type=int, default=600)
    s.add_argument('--out', help='new evidence file for the full result')
    s.add_argument('--accel', choices=['auto', 'on', 'off'],
                   help='warm resident engine workers: auto (default; batches and multi-step searches), on, off')
    s.set_defaults(fn=cmd_ocsr)
    s = sub.add_parser('predict', help='model predictions: cdx.py predict products "A.B" | retro "TARGET" | nmr "SMILES" | '
                                       'conditions "A.B" --products "P" '
                                       '[--engine NAME] [--json ARGS | --args FILE] [--out FILE]; always labelled as predictions')
    s.add_argument('task', choices=list(PREDICT))
    s.add_argument('smiles', nargs='?')
    s.add_argument('--products', help='with conditions: the product SMILES')
    s.add_argument('--engine')
    s.add_argument('--solvent', help='with nmr: solvent name (e.g. chloroform, dmso)')
    s.add_argument('--nucleus', help='with nmr: 1H, 13C or both')
    s.add_argument('--experimental-1h', help='with nmr: comma-separated or JSON list of measured 1H shifts (ppm)')
    s.add_argument('--experimental-13c', help='with nmr: comma-separated or JSON list of measured 13C shifts (ppm)')
    s.add_argument('--output-csv', help='with nmr: output CSV path for the simulated spectrum')
    s.add_argument('--json', help='further tool arguments as a JSON object or file (steps, count, nucleus, solvent, ...)')
    s.add_argument('--args', help='further tool arguments in a JSON file (or - for stdin)')
    s.add_argument('--out', help='new evidence file for the full result')
    s.add_argument('--accel', choices=['auto', 'on', 'off'],
                   help='warm resident engine workers: auto (default; batches and multi-step searches), on, off')
    s.set_defaults(fn=cmd_predict)
    s = sub.add_parser('engines', help='list the optional engines, what each is for and its disk use; '
                                       '--recommend NEED (a task such as ocsr, pdf or retrosynthesis; an unknown one '
                                       'lists them) suggests what to install (downloads nothing)')
    s.add_argument('--recommend', metavar='NEED')
    s.add_argument('--sizes', action='store_true', help='measure every engine folder again (slow; otherwise the size '
                                                        'recorded when the engine was installed is shown)')
    s.set_defaults(fn=cmd_engines)
    s = sub.add_parser('stop-daemons', help='stop the warm resident engine workers started by --accel')
    s.set_defaults(fn=cmd_stop_daemons)
    s = sub.add_parser('remove-engines', help='delete installed engines: cdx.py remove-engines molnextr [--yes] (dry run '
                                              'without --yes)')
    s.add_argument('rest', nargs=argparse.REMAINDER)
    s.set_defaults(fn=cmd_remove_engines)
    s = sub.add_parser('install-engines', help='install optional engines, each in its own environment: cdx.py install-engines '
                                               'molscribe molnextr molvec | --bundle ocsr-standard | --task ocsr [--dry-run] [--status]')
    s.add_argument('rest', nargs=argparse.REMAINDER)
    s.set_defaults(fn=cmd_install_engines)
    s = sub.add_parser('markush', help='Markush workflow: init, next, submit, status, validate, compile, enumerate, detect')
    s.add_argument('action', choices=['init', 'next', 'submit', 'status', 'validate', 'compile', 'enumerate', 'detect'])
    s.add_argument('workdir')
    s.add_argument('task', nargs='?', help='submit: the task id printed by next; compile/detect: output directory')
    s.add_argument('answer', nargs='?', help='submit: JSON answer file')
    s.add_argument('--image', help='init: the structure image (crop of the figure)')
    s.add_argument('--text', help='init: claim text (.txt or .pdf) with the variable definitions')
    s.add_argument('--crop', nargs=4, metavar=('X0', 'Y0', 'X1', 'Y1'), help='init: crop box in image pixels')
    s.add_argument('--reuse', help='init: earlier workdir whose answers are reused when the task input is unchanged')
    s.add_argument('--output-dir', help='compile/detect: new output directory')
    s.add_argument('--layout', help='compile: optional layout.json path')
    s.add_argument('--no-render', action='store_true', help='compile: skip native PNG rendering')
    s.add_argument('--count', type=int, default=5, help='enumerate: number of concrete SMILES members (1..200)')
    s.add_argument('--seed', type=int, default=0, help='enumerate: random seed')
    s.add_argument('--out', help='validate/compile/enumerate/detect: new JSON evidence file')
    s.set_defaults(fn=cmd_markush)
    s = sub.add_parser('doctor', help='runtime, extras, signatures, installation and capability report')
    s.add_argument('--paths', action='store_true', help='also print log, lock and temp locations')
    s.add_argument('--native', action='store_true', help='run the native ChemDraw render probe')
    s.add_argument('--office', action='store_true', help='run the Word/PowerPoint OLE probes')
    s.add_argument('--chemscript', action='store_true', help='run the ChemScript bridge ping')
    s.add_argument('--full', action='store_true', help='include the complete diagnose_runtime result')
    s.set_defaults(fn=cmd_doctor)
    s = sub.add_parser('office-edit', help='edit one ChemDraw object of a PPTX/DOCX in ChemDraw, then --finish')
    s.add_argument('target', help='the PPTX/DOCX, or with --finish the edit folder')
    s.add_argument('--object', type=int, help='object number from the listing (needed when there are several)')
    s.add_argument('--workdir', help='new edit folder (default: <document>_chemdraw_edit beside it)')
    s.add_argument('--no-open', action='store_true', help='do not open the drawing in ChemDraw')
    s.add_argument('--finish', action='store_true', help='write the saved drawing back to a new copy')
    s.add_argument('--output', help='with --finish: new Office file (default: <document>_replaced beside it)')
    s.add_argument('--wait', type=int, default=0, help='with --finish: seconds to wait for the save')
    s.add_argument('--pdf', action='store_true', help='with --finish: also export a PDF preview through Office')
    s.set_defaults(fn=cmd_office_edit)
    s = sub.add_parser('py', help='run the runtime Python: cdx.py py SCRIPT_OR_-m ... (helper scripts, examples)')
    s.add_argument('rest', nargs=argparse.REMAINDER)
    s.set_defaults(fn=cmd_py)
    s = sub.add_parser('calc', help="ChemDraw's own stoichiometry grid: cdx.py calc REACTION|file.cdxml [--output FILE] "
                                    '[--no-open] | cdx.py calc --read FILE (needs desktop ChemDraw, except --read)')
    s.add_argument('rest', nargs=argparse.REMAINDER)
    s.set_defaults(fn=cmd_calc)
    s = sub.add_parser('install-mappers', help='one-click install of the optional RXNMapper / LocalMapper atom-mapping '
                                               'backends beside the runtime: cdx.py install-mappers [rxnmapper] [localmapper] '
                                               '[--dry-run] [--status] (map_reaction_atoms works without them)')
    s.add_argument('rest', nargs=argparse.REMAINDER)
    s.set_defaults(fn=cmd_install_mappers)
    s = sub.add_parser('regen-signatures')  # maintainer: rewrite mcp-signatures.md and the runtime.json fingerprint
    s.set_defaults(fn=cmd_regen_signatures)
    s = sub.add_parser('regen-catalog')  # maintainer: rewrite the generated interface pages; --check only reports
    s.add_argument('--check', action='store_true', help='report stale pages and exit 1 instead of writing')
    s.set_defaults(fn=cmd_regen_catalog)
    ns = p.parse_args(argv)
    try:
        return ns.fn(ns)
    except OSError as exc:  # a missing or unreadable file is the user's to fix, not a crash
        raise SystemExit(f'{exc.strerror}: {exc.filename}' if exc.filename else str(exc)) from None


if __name__ == '__main__':
    raise SystemExit(main())
