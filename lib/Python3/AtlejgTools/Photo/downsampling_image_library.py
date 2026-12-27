"""Clone an image library with bounded image dimensions."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time
from builtins import *

from PIL import Image, ImageOps, UnidentifiedImageError

DEFAULT_MIN_FREE_GB = 10
DEFAULT_WORKER_FRACTION = 0.65
SUPPORTED_EXTENSIONS = {'.jpg', '.jpeg', '.png', '.webp', '.tif', '.tiff', '.bmp', '.gif'}


def has_enough_free_space(path: Path, minimum_free_bytes: int) -> bool:
    return shutil.disk_usage(path).free >= minimum_free_bytes


def process_image(task):
    src, dst, max_size, minimum_free_bytes, force = task
    temp_path = None
    try:
        if not force and dst.exists() and dst.stat().st_mtime_ns >= src.stat().st_mtime_ns:
            return 'skipped', None

        with Image.open(src) as original:
            if getattr(original, 'n_frames', 1) > 1:
                return 'animated', str(src)

            image_format = original.format
            if image_format not in {'JPEG', 'PNG', 'WEBP', 'TIFF', 'BMP', 'GIF'}:
                return 'unsupported', str(src)

            icc_profile = original.info.get('icc_profile')
            exif = original.getexif()
            image = ImageOps.exif_transpose(original)
            image.thumbnail((max_size, max_size), Image.Resampling.LANCZOS)

            save_kwargs = {}
            if image_format == 'JPEG':
                if image.mode not in ('RGB', 'L'):
                    image = image.convert('RGB')
                save_kwargs.update(quality=95, optimize=True, progressive=True)
            elif image_format == 'PNG':
                save_kwargs['optimize'] = True
            elif image_format == 'WEBP':
                save_kwargs.update(quality=95, method=6)
            elif image_format == 'TIFF':
                save_kwargs['compression'] = 'tiff_deflate'

            if icc_profile and image_format in {'JPEG', 'PNG', 'WEBP', 'TIFF'}:
                save_kwargs['icc_profile'] = icc_profile

            # Preserve EXIF where supported, but clear the old orientation
            # because exif_transpose() already rotated the pixels.
            if image_format in {'JPEG', 'PNG', 'WEBP', 'TIFF'} and exif:
                exif[274] = 1
                save_kwargs['exif'] = exif.tobytes()

            dst.parent.mkdir(parents=True, exist_ok=True)
            if not has_enough_free_space(dst.parent, minimum_free_bytes):
                return 'disk_full', str(dst.parent)

            fd, temp_name = tempfile.mkstemp(prefix='.downsample_', suffix=dst.suffix, dir=dst.parent)
            os.close(fd)
            temp_path = Path(temp_name)
            image.save(temp_path, format=image_format, **save_kwargs)

            if not has_enough_free_space(dst.parent, minimum_free_bytes):
                return 'disk_full', str(dst.parent)

            src_stat = src.stat()
            os.utime(temp_path, ns=(src_stat.st_atime_ns, src_stat.st_mtime_ns))
            os.replace(temp_path, dst)
            temp_path = None
            return 'ok', None

    except (UnidentifiedImageError, Image.DecompressionBombError) as exc:
        return 'invalid', f'{src}: {exc}'
    except Exception as exc:
        return 'error', f'{src}: {exc}'
    finally:
        if temp_path is not None:
            try:
                temp_path.unlink(missing_ok=True)
            except OSError:
                pass


def resize_images(input_root, output_root, max_size, *, include_input_root=True,
                  minimum_free_gb=DEFAULT_MIN_FREE_GB, max_workers=None, force=False):
    input_root = Path(input_root).resolve()
    output_root = Path(output_root).resolve()
    if not input_root.is_dir():
        raise ValueError(f'Input directory does not exist: {input_root}')
    if max_size < 1:
        raise ValueError('max_size must be >= 1')
    if minimum_free_gb < 0:
        raise ValueError('minimum_free_gb must be >= 0')
    if max_workers is None:
        max_workers = max(1, int((os.cpu_count() or 1) * DEFAULT_WORKER_FRACTION))
    if max_workers < 1:
        raise ValueError('max_workers must be >= 1')
    if output_root == input_root or output_root.is_relative_to(input_root):
        raise ValueError('Output directory cannot be the input directory or inside it')

    minimum_free_bytes = int(minimum_free_gb * 1024**3)
    output_root.mkdir(parents=True, exist_ok=True)
    if not has_enough_free_space(output_root, minimum_free_bytes):
        raise RuntimeError('Insufficient free disk space before starting')

    structure_root = input_root.parent if include_input_root else input_root
    tasks = [
        (src, output_root / src.relative_to(structure_root), max_size, minimum_free_bytes, force)
        for src in input_root.rglob('*')
        if src.is_file() and src.suffix.lower() in SUPPORTED_EXTENSIONS
    ]
    total = len(tasks)
    stats = Counter()
    if not total:
        print('No supported image filenames found.')
        return stats

    print(f'Source: {input_root}\nDestination: {output_root}\nImages: {total}')
    print(f'Maximum dimension: {max_size}px | Workers: {max_workers} | '
          f'Mode: {"sequential" if max_workers == 1 else "parallel"}')
    print(f'Minimum free space: {minimum_free_gb} GiB | Force: {force}')
    start = time.monotonic()

    def record(result, completed):
        status, detail = result
        stats[status] += 1
        if status == 'disk_full':
            raise RuntimeError(f'Free disk space below threshold: {detail}')
        if status in {'error', 'invalid', 'animated', 'unsupported'}:
            print(f'\n{status.upper()}: {detail}', flush=True)
        if completed % 25 == 0 or completed == total:
            elapsed = max(time.monotonic() - start, 0.001)
            print(f'\r{completed}/{total} ({completed / total:.1%}), '
                  f'{completed / elapsed:.1f} images/s', end='', flush=True)

    if max_workers == 1:
        # No executor or multiprocessing is used in this branch.
        for completed, task in enumerate(tasks, 1):
            record(process_image(task), completed)
    else:
        # Keep a bounded number of tasks in flight, rather than submitting
        # the entire library to the executor at once.
        task_iter = iter(tasks)
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            pending = {}
            for _ in range(min(total, max_workers * 2)):
                task = next(task_iter)
                pending[executor.submit(process_image, task)] = task
            completed = 0
            while pending:
                future = next(as_completed(pending))
                pending.pop(future)
                completed += 1
                result = future.result()
                if result[0] == 'disk_full':
                    for outstanding in pending:
                        outstanding.cancel()
                    record(result, completed)
                record(result, completed)
                task = next(task_iter, None)
                if task is not None:
                    pending[executor.submit(process_image, task)] = task

    print('\n\nSummary:')
    for status in ('ok', 'skipped', 'animated', 'unsupported', 'invalid', 'error'):
        print(f'  {status}: {stats[status]}')
    print(f'Elapsed: {time.monotonic() - start:.1f} seconds')
    return stats


if __name__ == '__main__':
    # --------------------------------------------------------
    # Command-line arguments
    # --------------------------------------------------------
    parser = argparse.ArgumentParser(description='Clone and downsample an image library.')
    parser.add_argument('input_root', type=Path, help='Source image directory')
    parser.add_argument('output_root', type=Path, help='Destination directory')
    parser.add_argument('max_size', type=int, help='Maximum width or height in pixels')
    parser.add_argument('workers', type=int, nargs='?', default=None,
                        help='Worker processes (1 = sequential, omitted = automatic)')
    parser.add_argument('--min-free-gb', type=float, default=DEFAULT_MIN_FREE_GB,
                        help='Minimum free disk space in GiB (default: 10)')
    parser.add_argument('--force', action='store_true', help='Reprocess existing images')
    parser.add_argument('--exclude-input-root', action='store_true',
                        help='Do not include the source folder name in output structure')
    args = parser.parse_args()

    # --------------------------------------------------------
    # Explicit configuration
    # --------------------------------------------------------
    input_root = args.input_root
    output_root = args.output_root
    max_size = args.max_size
    max_workers = args.workers
    minimum_free_gb = args.min_free_gb
    force = args.force
    include_input_root = not args.exclude_input_root

    # --------------------------------------------------------
    # Validation
    # --------------------------------------------------------
    if max_size < 1:
        parser.error('max_size must be >= 1')
    if max_workers is not None and max_workers < 1:
        parser.error('workers must be >= 1')
    if minimum_free_gb < 0:
        parser.error('--min-free-gb must be >= 0')

    # --------------------------------------------------------
    # Execution
    # --------------------------------------------------------
    try:
        stats = resize_images(
            input_root=input_root,
            output_root=output_root,
            max_size=max_size,
            max_workers=max_workers,
            minimum_free_gb=minimum_free_gb,
            include_input_root=include_input_root,
            force=force,
        )
        if stats['error'] or stats['invalid'] or stats['unsupported']:
            sys.exit(1)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f'\nABORTED: {exc}', file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print('\nInterrupted by user.', file=sys.stderr)
        sys.exit(130)
