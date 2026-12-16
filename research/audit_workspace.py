"""Read-only material audit; --write-index also refreshes the manuscript index.

This checks file integrity and catalogue coverage, not mathematical correctness.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parent.parent
RESEARCH = ROOT / 'research'


def git(*args):
    return subprocess.check_output(['git', *args], cwd=ROOT, text=True,
                                   encoding='utf-8').strip()


def manuscripts():
    # Follow Git's exclusions: downloaded reference copies in sources/ stay local.
    names = git('ls-files', '--cached', '--others', '--exclude-standard',
                '--', 'research/*.md').splitlines()
    return sorted((ROOT / name for name in set(names)),
                  key=lambda p: p.relative_to(ROOT).as_posix())


def write_index():
    paths = manuscripts()
    lines = [
        '# 手稿目录', '',
        '目录按工作区内专题的原路径生成。', '',
        '先读 [交接](HANDOFF.md) 与 [当前未完成事项](OPEN_PROBLEMS.md)。'
        '[研究状态](RESEARCH_STATUS.md)保留历史范围；下表按文件名排序，不表示结论优先级或独立审查通过。', '',
        f'收录 research/ 中全部 {len(paths)} 份 Markdown 专题；'
        '各稿正文列有对应复算程序、JSON 证书或文献。程序和报告继续保留在原目录。', '',
        '| 手稿 | 原文件 |', '| --- | --- |',
    ]
    for path in paths:
        content = path.read_text(encoding='utf-8-sig')
        title = next((s[2:].strip() for s in content.splitlines()
                      if s.startswith('# ')), path.stem)
        title = title.replace('|', r'\|')
        rel = path.relative_to(ROOT).as_posix()
        lines.append(f'| [{title}]({rel}) | `{path.name}` |')
    (ROOT / 'MANUSCRIPT_INDEX.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')


def audit():
    errors = []
    reports = checks = 0
    for path in sorted(RESEARCH.glob('*.json')):
        try:
            data = json.loads(path.read_text(encoding='utf-8-sig'))
        except (UnicodeError, json.JSONDecodeError) as exc:
            errors.append(f'{path.name}: unreadable JSON: {exc}')
            continue
        if not isinstance(data, dict):
            continue
        found = False
        for key in ('source_sha256', 'input_sha256'):
            mapping = data.get(key)
            if not isinstance(mapping, dict):
                continue
            for name, digest in mapping.items():
                if not isinstance(digest, str) or not re.fullmatch(r'[0-9a-fA-F]{64}', digest):
                    continue
                found = True
                checks += 1
                candidates = (RESEARCH / name, ROOT / name, Path(name))
                source = next((p for p in candidates if p.is_file()), None)
                if source is None:
                    errors.append(f'{path.name}: missing source {name}')
                elif hashlib.sha256(source.read_bytes()).hexdigest() != digest.lower():
                    errors.append(f'{path.name}: source hash mismatch {name}')
        reports += int(found)

    # Verify the navigation links in the newly organised entry documents.
    links = 0
    for name in ('HANDOFF.md', 'OPEN_PROBLEMS.md', 'MANUSCRIPT_INDEX.md', 'KUMMER_PROOF_WORKING.md'):
        path = ROOT / name
        if not path.exists():
            errors.append(f'missing entry document: {name}')
            continue
        for target in re.findall(r'\]\(([^)]+)\)', path.read_text(encoding='utf-8')):
            if '://' in target or target.startswith('#'):
                continue
            links += 1
            if not (ROOT / target.split('#')[0]).exists():
                errors.append(f'{name}: broken link {target}')
    index = (ROOT / 'MANUSCRIPT_INDEX.md').read_text(encoding='utf-8')
    for path in manuscripts():
        if f']({path.relative_to(ROOT).as_posix()})' not in index:
            errors.append(f'uncatalogued manuscript: {path.name}')

    # Compare proposed new files against the fetched remote tree using Git blob IDs.
    remote = git('rev-parse', 'origin/main')
    remote_blobs = {}
    for line in git('ls-tree', '-r', 'origin/main').splitlines():
        metadata, name = line.split('\t', 1)
        mode, kind, oid = metadata.split()
        if kind == 'blob':
            remote_blobs.setdefault(oid, []).append(name)
    algorithm = git('rev-parse', '--show-object-format')
    new_files = git('ls-files', '--others', '--exclude-standard').splitlines()
    duplicates = []
    for name in new_files:
        raw = (ROOT / name).read_bytes()
        blob = hashlib.new(algorithm, f'blob {len(raw)}\0'.encode() + raw).hexdigest()
        if blob in remote_blobs:
            duplicates.append({'local': name, 'existing_remote': remote_blobs[blob]})
    result = dict(remote_base=remote, manuscripts=len(manuscripts()),
                  reports_with_source_hashes=reports, source_hashes_checked=checks,
                  entry_links_checked=links, new_files=len(new_files),
                  new_files_duplicating_remote_content=duplicates, errors=errors,
                  scope='Material integrity and catalogue only; no proof certification.')
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return bool(errors or duplicates)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-index', action='store_true')
    args = parser.parse_args()
    if args.write_index:
        write_index()
    raise SystemExit(audit())
