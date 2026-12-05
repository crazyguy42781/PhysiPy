# SPDX-License-Identifier: MIT
"""Optional helper that shows how a PhysiPy function got its answer.

    >>> import PhysiPy
    >>> from PhysiPy import Mechanics
    >>> PhysiPy.explain(Mechanics.kinetic_energy, 2, 3)
    Mechanics.kinetic_energy
      Return kinetic energy: KE = mv^2 / 2.

      mass     = 2     Mass (kg).
      velocity = 3     Speed (m/s).
      result   = 9.0   Kinetic energy (J).
    9.0

``explain`` prints the explanation and *returns the result*, so it can stand
in for the normal call. ``describe`` returns the same text as a string.
Called with only a function (no values), both show its documentation without
calculating anything.

The explanation is read from each function's docstring, so it always matches
the documented units. The functions themselves are not changed: there is no
``print=`` argument to add to them.
"""
import inspect
import re


def _split_docstring(doc):
    """Return (summary, {argument: description}, returns_text)."""
    if not doc:
        return "", {}, ""
    lines = inspect.cleandoc(doc).splitlines()
    summary_lines = []
    for line in lines:
        if not line.strip() or line.strip() in ("Args:", "Returns:", "Raises:"):
            break
        summary_lines.append(line.strip())
    summary = " ".join(summary_lines)

    arguments, returns = {}, []
    section, current = None, None
    for line in lines:
        stripped = line.strip()
        if stripped in ("Args:", "Returns:", "Raises:"):
            section, current = stripped[:-1], None
            continue
        if section is None:
            continue
        if not stripped:
            if section == "Returns":
                continue
            current = None
            continue
        if not line.startswith(" "):
            section = None
            continue
        if section == "Args":
            match = re.match(r"\s{1,4}(\*{0,2}\w+):\s*(.*)$", line)
            if match and len(line) - len(line.lstrip()) <= 4:
                current = match.group(1).lstrip("*")
                arguments[current] = match.group(2).strip()
            elif current:
                arguments[current] += " " + stripped
        elif section == "Returns":
            returns.append(stripped)
    return summary, arguments, " ".join(returns)


def _short(text):
    """First sentence of a description."""
    match = re.match(r"(.*?\.)(\s|$)", text)
    return match.group(1) if match else text


def _label(func):
    module = getattr(func, "__module__", "") or ""
    name = module.rsplit(".", 1)[-1]
    return f"{name}.{func.__name__}" if name and name != "__main__" else func.__name__


def describe(func, *args, **kwargs):
    """Return a text explanation of a function call.

    With values, the function is called and the inputs and the result are
    shown with their units. With no values, only the documentation is shown.

    Args:
        func: A PhysiPy function, for example ``Mechanics.kinetic_energy``.
        *args: Values to pass to the function.
        **kwargs: Keyword values to pass to the function.

    Returns:
        The explanation as a string.
    """
    text, _ = _build(func, args, kwargs)
    return text


def explain(func, *args, **kwargs):
    """Print an explanation of a function call, and return its result.

    Args:
        func: A PhysiPy function, for example ``Mechanics.kinetic_energy``.
        *args: Values to pass to the function.
        **kwargs: Keyword values to pass to the function.

    Returns:
        The function's result, or None when called without values.
    """
    text, result = _build(func, args, kwargs)
    print(text)
    return result


def _build(func, args, kwargs):
    if not callable(func):
        raise TypeError("explain() needs a function, for example "
                        "explain(Mechanics.kinetic_energy, 2, 3).")
    summary, arg_docs, returns = _split_docstring(inspect.getdoc(func))
    signature = inspect.signature(func)
    out = [_label(func)]
    if summary:
        out.append(f"  {summary}")
    out.append("")

    if not args and not kwargs:
        for name, parameter in signature.parameters.items():
            default = "" if parameter.default is parameter.empty \
                else f"  (optional, default {parameter.default!r})"
            out.append(f"  {name}{default}")
            if name in arg_docs:
                out.append(f"      {_short(arg_docs[name])}")
        if returns:
            out.append(f"  returns: {returns}")
        return "\n".join(out), None

    bound = signature.bind(*args, **kwargs)
    result = func(*args, **kwargs)
    bound.apply_defaults()
    rows = []
    for name, value in bound.arguments.items():
        if value is None and signature.parameters[name].default is None:
            shown = "default"
        else:
            shown = str(value)
        rows.append((name, shown, _short(arg_docs.get(name, ""))))
    rows.append(("result", str(result), returns))
    name_width = max(len(r[0]) for r in rows)
    value_width = max(len(r[1]) for r in rows)
    for name, shown, note in rows:
        out.append(f"  {name:<{name_width}} = {shown:<{value_width}}   {note}".rstrip())
    return "\n".join(out), result