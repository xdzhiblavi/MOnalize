import project_configuration as cfg
import re
import subprocess
import os
import utils.emit as emit


class LogFileParser:
    """Obtains total charge, multiplicity and number of imaginary frequencies from ORCA files"""

    TOTAL_CHARGE_LINE = "Total Charge"
    MULTIPLICITY_LINE = "Multiplicity"

    def __init__(self, filepath):
        self.filepath = filepath
        self.charge = None
        self.multiplicity = None
        self.num_imfreq = None

    def parse(self):
        """Returns charge, multiplicity and number of imaginary frequencies obtained from ORCA file"""

        try:
            with open(self.filepath, "r", encoding="utf-8") as file:
                lines = file.readlines()
                self.parse_charge_and_multiplicity(lines)
                self.parse_number_of_imaginary_modes(lines)
        except Exception as e:
            emit.log(f"error reading {self.filepath}: {e}")
        return self.charge, self.multiplicity, self.num_imfreq

    def parse_charge_and_multiplicity(self, lines):
        """Returns charge and multiplicity obtained from ORCA file"""

        for line in lines:
            if self.TOTAL_CHARGE_LINE in line:
                parts = line.strip().split()
                for part in reversed(parts):
                    if part.lstrip("-").isdigit():
                        self.charge = int(part)
                        break
            if self.MULTIPLICITY_LINE in line:
                parts = line.strip().split()
                for part in reversed(parts):
                    if part.isdigit():
                        self.multiplicity = int(part)
                        break
            if self.charge is not None and self.multiplicity is not None:
                break

    def parse_number_of_imaginary_modes(self, lines):
        """Returns charge number of imaginary frequencies obtained from ORCA file, ensuring it is in the last section"""

        vib_sections = []
        current_section = None
        for i, line in enumerate(lines):
            if "VIBRATIONAL FREQUENCIES" in line:
                current_section = {"start": i, "end": None, "count": 0}
            elif current_section and "NORMAL MODES" in line:
                current_section["end"] = i
                vib_sections.append(current_section)
                current_section = None
            elif current_section and "***imaginary mode***" in line:
                current_section["count"] += 1
        if vib_sections:
            self.num_imfreq = vib_sections[-1]["count"]


class GoodVibesError(RuntimeError):
    """Stops the entire pipeline from crashing if GoodVibes throws runtime error"""

    pass


class GoodVibesManager:
    """Verifies the installation of GoodVibes2 from https://github.com/TheorChemGroup/GoodVibes2.git"""

    def __init__(self):
        pass

    def compare_version(self, line="GoodVibes-2") -> bool:
        """Compares version of goodvibes called by 'python -m goodvibes' with GoodVibes2 version"""

        try:
            result = subprocess.run(
                ["python", "-m", "goodvibes", "-h"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=True,
            )

            output = result.stdout
            match = re.search(r"--version\s+([^\s]+)", output)

            if match is None:
                emit.both("Could not find version info in goodvibes output.")
                return False

            elif match.group(1).startswith(line):
                emit.both("✓ GoodVibes2 installation verified")
                return True

            else:
                emit.both(
                    "✗ GoodVibes2 failed version verification. Please make sure to install "
                    "GoodVibes2 from https://github.com/TheorChemGroup/GoodVibes2.git\n"
                )
                return False

        except FileNotFoundError:
            emit.both(
                "Error: 'goodvibes' command not found. Is GoodVibes2 installed and in your PATH?"
            )
            return False
        except subprocess.CalledProcessError as e:
            emit.both(f"Error running 'goodvibes --version': {e}")
            emit.log(f"stderr: {e.stderr}")
            return False


class GoodVibesRunner:
    """Runs GoodVibes2 to compute thermochemical data from electronic structure calculations in ORCA"""

    def __init__(self):
        self.available = None  # None = unchecked, bool after check_available()

    def check_available(self):
        if self.available is None:
            self.available = GoodVibesManager().compare_version()
        return self.available

    def extract_energies_from_goodvibes_output(self, output):
        """Extracts Electronic (E) and Gibbs free energies with quasi-harmonic corrections (qhG)
        from GoodVibes2 output lines"""

        lines = output.splitlines()
        header_line = None
        data_line = None

        for line in lines:
            if all(k in line for k in ("ZPE", "qh-G(T)", "T.S")):
                header_line = line
            elif line.strip().startswith("o"):
                data_line = line
        try:
            headers = header_line.split()
            values = data_line.split()
            E_index = headers.index("E") + 1
            qhg_index = headers.index("qh-G(T)") + 1
            E_value = float(values[E_index])
            qhg_value = float(values[qhg_index])

            return E_value, qhg_value

        except (ValueError, IndexError) as e:
            emit.log(f"Warning: Error parsing: {e}")
            return None, None

    def _extract_e_from_log(self, filepath):
        """Read FINAL SINGLE POINT ENERGY (Hartree E) directly from an ORCA .log
        Useful when GoodVibes fails/isn't available->Electronic energies will still be present
        """

        last_e = None
        try:
            with open(filepath, "r", encoding="utf-8") as f:
                for line in f:
                    if "FINAL SINGLE POINT ENERGY" in line:
                        try:
                            last_e = float(line.split()[-1])
                        except (ValueError, IndexError):
                            continue
        except Exception as e:
            emit.log(
                f"Warning: could not read E from {filepath}: {e}. ORCA job unfinished or file corrupted"
            )
            return None
        if last_e is None:
            emit.log(
                f"Warning: no FINAL SINGLE POINT ENERGY found in {filepath}. ORCA job unfinished or file corrupted"
            )
        return last_e

    def run(self, filepath):
        """Runs GoodVibes with the settings from cfg.GOODVIBES_SETTINGS"""

        if not self.check_available():
            return self._extract_e_from_log(filepath), None

        s = cfg.GOODVIBES_SETTINGS
        cmd = [
            "python",
            "-m",
            "goodvibes",
            filepath,
            "--qs",
            s["qs"],
            "--fs",
            str(s["fs"]),
            "-t",
            str(s["temperature"]),
            "-c",
            str(s["concentration"]),
            "-v",
            str(s["scale_factor"]),
            "--invertifreq",
            s["invert_freq"],
        ]
        try:
            env = os.environ.copy()
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                check=True,
                env=env,
            )

            E, qhG = self.extract_energies_from_goodvibes_output(result.stdout)
            if E is None:
                emit.log(
                    f"  Warning: GoodVibes could not parse {os.path.basename(filepath)} "
                    f"(likely single-point without frequencies); using ORCA energy from log."
                )
                E = self._extract_e_from_log(filepath)

            return E, qhG

        except subprocess.CalledProcessError as e:
            raise GoodVibesError(f"GoodVibes failed for {filepath}:\n{e.stderr}") from e
