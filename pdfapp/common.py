import math


class InputError(ValueError):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code
        self.message = message


def number(config, name, low, high, default=None):
    value = config.get(name, default)
    try:
        if isinstance(value, bool):
            raise ValueError
        parsed = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise InputError("invalid_parameter", f"请输入有效的 {name}。") from exc
    if not math.isfinite(parsed) or not low <= parsed <= high:
        raise InputError("invalid_parameter", f"{name} 的允许范围为 {low}–{high}。")
    return parsed
