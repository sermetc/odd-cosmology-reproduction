"""Small, dependency-free helpers for the reproduction and verification logs."""

import os
import shutil
import sys
import textwrap


def _symbols():
    try:
        "✓✗─".encode(sys.stdout.encoding or "ascii")
    except UnicodeEncodeError:
        return "[OK]", "[FAIL]", "-"
    return "✓", "✗", "─"


_OK, _FAIL, _RULE = _symbols()
_COLOR = sys.stdout.isatty() and "NO_COLOR" not in os.environ and os.getenv("TERM") != "dumb"
_WIDTH = min(96, shutil.get_terminal_size().columns)


def _style(text, code):
    return f"\033[{code}m{text}\033[0m" if _COLOR else text


def heading(title):
    step = os.getenv("ODD_STEP", "")
    label = f"{step}  {title}" if step else title
    rule = _RULE * max(0, _WIDTH - len(label) - 4)
    bar = "  " + _style(rule, "2;36") if rule else ""
    print("\n" + _style(_wrap(label, ""), "1;36") + bar, flush=True)


def group(title):
    print("\n" + _style(_wrap(title, "  "), "1"), flush=True)


def _wrap(text, indent):
    return textwrap.fill(text, width=_WIDTH, initial_indent=indent, subsequent_indent=" " * len(indent),
                         break_long_words=False, break_on_hyphens=False)


def info(text):
    indent = 4 + len(text) - len(text.lstrip())
    print(_wrap(text.lstrip(), " " * indent), flush=True)


def outcome(ok, name, detail=""):
    mark, color = (_OK, "1;32") if ok else (_FAIL, "1;31")
    prefix = f"  {mark} "
    # Wrap before adding ANSI escapes so continuation lines align with the label.
    message = _wrap(name, prefix).replace(mark, _style(mark, color), 1)
    if detail:
        extra = f"  [{detail}]"
        if len(prefix) + len(name) + len(extra) > _WIDTH:
            extra = "\n" + _wrap(f"[{detail}]", " " * (len(prefix) + 2))
        message += _style(extra, "2")
    print(message, flush=True)


def passed(name, detail=""):
    outcome(True, name, detail)


def written(*paths):
    for path in paths:
        passed(f"Wrote {path}")


def table(headers, rows):
    """Align short labels on the left and numeric results on the right."""
    data = [tuple(map(str, row)) for row in rows]
    space = _WIDTH - 4 - 3 * (len(headers) - 1)
    labels = [headers]
    widths = [max(map(len, column)) for column in zip(headers, *data)]
    if sum(widths) > space:
        # Split long headings first so narrow terminals can still show the columns.
        labels = list(zip(*(label.rpartition(" ")[::2] for label in headers)))
        widths = [max(map(len, column)) for column in zip(*labels, *data)]
    if sum(widths) > space:
        for row in data:
            values = (f"{key} = {value}" for key, value in zip(headers[1:], row[1:]))
            info(f"{row[0]}    " + ", ".join(values))
        return
    for i, row in enumerate(labels + data):
        if not any(row):
            continue
        line = "   ".join(cell.rjust(w) if j else cell.ljust(w)
                          for j, (cell, w) in enumerate(zip(row, widths)))
        print("    " + (_style(line.rstrip(), "1") if i < len(labels) else line))


if __name__ == "__main__" and sys.argv[1:]:
    # Make supplies the final result, including the script name on an early exit.
    print()
    if sys.argv[1] == "--failed":
        outcome(False, f"Verification stopped in {sys.argv[2]}")
    else:
        passed(sys.argv[1])
    print()
