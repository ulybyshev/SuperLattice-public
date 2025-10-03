import numpy as np
import math


def safe_eval(expression_str):
    """Safely evaluate mathematical expressions with numpy and math functions.
    Evaluation is done with Python's built-in eval in a restricted namespace.
    """
    try:
        safe_dict = {
            "__builtins__": {},
            "np": np,
            "sqrt": np.sqrt,
            "sin": np.sin,
            "cos": np.cos,
            "tan": np.tan,
            "pi": np.pi,
            "e": np.e,
            "exp": np.exp,
            "log": np.log,
            "abs": np.abs,
            "pow": np.power,
            "math": math,
        }
        return float(eval(str(expression_str), safe_dict))
    except Exception:
        return float(expression_str)
