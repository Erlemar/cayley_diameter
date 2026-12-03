"""Copy a stable research snapshot to the already-authorized Drive folder.

Complete proofs and clearly labelled exploratory reports are both retained.
Generated source-enumeration dumps and executable build products are omitted.
This records copy hashes and VFS upload state, not a mathematical conclusion.
"""

from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import time


SOURCE = Path('/home/artgor/cayley/diameter_codex_2026_11_20')
DEST = Path('/home/artgor/gdrive/cayley_wrapped4_diameter_2026_11_20')
META = Path('/home/artgor/.cache/rclone/vfsMeta/gdrive/cayley_wrapped4_diameter_2026_11_20')
URL = 'https://drive.google.com/drive/folders/1SlpOXNKpt8EYkk5_XIYoaYAOWtXvfhcr'
GROUPS = ('full_goal', 'general_induction_goal',
          'zero_corridor_review/general_compatible_goal', 'dense_bank_goal')
EXTENSIONS = {'.md', '.py', '.json', '.jsonl', '.cpp', '.h', '.txt'}


def stable_read(path):
    for _ in range(3):
        before = path.stat()
        data = path.read_bytes()
        after = path.stat()
        if (before.st_size, before.st_mtime_ns) == (after.st_size, after.st_mtime_ns):
            return data
        time.sleep(0.2)
    raise RuntimeError('Source changed repeatedly during snapshot: ' + str(path))


def dirty_files():
    dirty = []
    for path in META.rglob('*'):
        if not path.is_file():
            continue
        try:
            item = json.loads(path.read_text())
        except (OSError, ValueError):
            continue
        if item.get('Dirty'):
            dirty.append(str(path.relative_to(META)))
    return dirty


def main():
    previous = json.loads((DEST / 'codex_manifest.json').read_text())
    paths = {item['path'] for item in previous['files']}
    omitted = []
    for group in GROUPS:
        for path in (SOURCE / group).rglob('*'):
            if not path.is_file() or '__pycache__' in path.parts:
                continue
            relative = str(path.relative_to(SOURCE))
            if relative == 'full_goal/drive_checkpoint_manifest.json':
                continue
            if path.suffix not in EXTENSIONS or path.name.endswith('.sources.txt'):
                omitted.append(relative)
                continue
            if path.stat().st_size > 10_000_000:
                omitted.append(relative)
                continue
            paths.add(relative)
    paths.update(('START_HERE.md', 'STATUS.md'))
    records = []
    skipped_changing = []
    for relative in sorted(paths):
        path = SOURCE / relative
        data = stable_read(path)
        if path.suffix == '.json':
            try:
                json.loads(data)
            except ValueError:
                skipped_changing.append(relative)
                continue
        target = DEST / 'codex' / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists() or target.read_bytes() != data:
            target.write_bytes(data)
        digest = sha256(data).hexdigest()
        if sha256(target.read_bytes()).hexdigest() != digest:
            raise RuntimeError('Drive copy hash mismatch: ' + relative)
        records.append({'path': relative, 'bytes': len(data), 'sha256': digest})
    stamp = datetime.now(timezone.utc).isoformat()
    manifest = {
        'created_utc': previous['created_utc'], 'updated_utc': stamp,
        'scope': 'proofs, verifiers and labelled exploratory research snapshots; full general upper remains open',
        'source_directory': str(SOURCE), 'remote_folder_url': URL,
        'copy_hashes_verified': True, 'files': records,
        'omitted_generated_or_binary_files': sorted(omitted),
        'skipped_invalid_json_snapshots': skipped_changing,
    }
    payload = (json.dumps(manifest, indent=2) + '\n').encode()
    (DEST / 'codex_manifest.json').write_bytes(payload)
    (SOURCE / 'full_goal/drive_checkpoint_manifest.json').write_bytes(payload)
    note = stable_read(Path('/home/artgor/cayley/diameter_coordination_2026_11_20.md'))
    (DEST / 'coordination.md').write_bytes(note)
    (DEST / 'START_HERE.md').write_text(
        '# Wrapped four-cycle diameter research\n\n'
        'Read codex/START_HERE.md and codex/STATUS.md for the current proofs '
        'and remaining obligations. The full universal upper bound remains open.\n\n'
        'codex_manifest.json records exact snapshot hashes. Complete theorems '
        'and exploratory capped reports are distinguished in their source documents. '
        'coordination.md records coordination with the authorized Claude session.\n')
    print(json.dumps({'copied_files': len(records),
                      'copied_bytes': sum(r['bytes'] for r in records),
                      'skipped_invalid_json': skipped_changing}), flush=True)
    deadline = time.monotonic() + 300
    while True:
        pending = dirty_files()
        if not pending:
            break
        if time.monotonic() >= deadline:
            raise RuntimeError('VFS uploads still pending: ' + json.dumps(pending))
        time.sleep(2)
    for record in records:
        if sha256((DEST / 'codex' / record['path']).read_bytes()).hexdigest() != record['sha256']:
            raise RuntimeError('Final copy hash mismatch: ' + record['path'])
    report = {
        'verified_utc': datetime.now(timezone.utc).isoformat(),
        'files_hash_checked': len(records),
        'total_bytes': sum(r['bytes'] for r in records),
        'vfs_dirty_files': 0, 'remote_folder_url': URL,
        'general_upper_bound_proved': False,
        'skipped_invalid_json_snapshots': skipped_changing,
    }
    Path('/home/artgor/cayley/diameter_backup_verification_2026_11_20.json').write_text(
        json.dumps(report, indent=2) + '\n')
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
