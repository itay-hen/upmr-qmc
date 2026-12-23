"""Run after make and make -C general from the repository root."""
import math
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
general = here.parent


def run(exe, model, beta, *options):
    cmd = [str(exe), "--spec", str(here / "models" / model), "--beta", str(beta),
           "--seed", "3", "--sweeps", "100000", "--therm", "10000", *options]
    output = subprocess.check_output(cmd, text=True)
    data = {}
    for line in output.splitlines():
        if line.startswith("RESULT "):
            values = line.split()[1:]
            for i in range(0, len(values), 3):
                data[values[i]] = tuple(map(float, values[i+1:i+3]))
    return data


# beta H = Z - X has eigenvalues +/-sqrt(2).
c = math.tanh(math.sqrt(2)) / math.sqrt(2)
for exe in (general / "upmr", general.parent / "upmr_gen"):
    values = run(exe, "tiny_field.spec", 1e15)
    for name, target in (("sz", -c/2), ("q", c), ("E", -2e-15*c)):
        mean, error = values[name]
        print(exe.name, name, mean, error, "exact", target)
        assert 0 < error < abs(target)/10 and abs(mean-target) < 5*error

values = run(general / "upmr", "mixed.spec", 2, "--measure-every", "2",
             "--corr-every", "2", "--corr", "sz:x", "--tau", "0")
mean, error = values["C[sz,x](0)"]
assert math.isfinite(mean) and 0 < error < 1
