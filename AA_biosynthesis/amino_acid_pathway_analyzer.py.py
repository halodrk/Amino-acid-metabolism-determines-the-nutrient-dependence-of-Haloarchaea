#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Amino Acid Biosynthesis Pathway Analyzer for GhostKOALA Results

Analyzes GhostKOALA annotation results and maps them to amino acid biosynthesis
pathways using KEGG module definitions. Supports full KEGG module boolean syntax:

  KEGG Module Syntax:
    K00001 K00002       → sequential steps (both required)
    K00001,K00002       → alternatives (either satisfies the step)
    K00001+K00002       → subunit complex (both required as a unit)
    (K00001,K00002)     → grouped alternatives
    (K00001+K00002,K00003) → complex OR single enzyme

  For modules without inline definitions (e.g. M00016), the script queries
  the KEGG REST API to fetch and parse the module definition automatically.
"""

import argparse
import json
import re
import sys
import time
import urllib.request
import urllib.error
from typing import Dict, List, Optional, Set, Tuple, Any
from dataclasses import dataclass
from pathlib import Path


# ── Configuration ──────────────────────────────────────────────────────────────

@dataclass
class Config:
    """Configuration settings for the analyzer."""
    api_timeout: int = 10
    max_retries: int = 3
    retry_delay: float = 1.0
    max_workers: int = 5
    enable_parallel: bool = False


# ── KEGG Module definitions ───────────────────────────────────────────────────

AA_MODULES: Dict[str, List[dict]] = {
    "Alanine": [
        {
            "id": "custom_Ala",
            "name": "Alanine biosynthesis (transamination & dehydrogenase)",
            "definition": "K19244,K00259,K00814,K00830,K14260",
        },
    ],
    "Arginine": [
        {"id": "M00845", "name": "Arginine biosynthesis, acetylcitrulline pathway"},
        {
            "id": "custom_Arg_LysW",
            "name": "Arginine biosynthesis (LysW-mediated Ornithine => Arginine)",
            "definition": "K05826 K19412 K05828 K05829 K05830 K05831 K00611 K01940 K01755",
        },
    ],
    "Asparagine": [
        {"id": "custom_Asn", "name": "Asparagine biosynthesis", "definition": "K01953,K01914"},
    ],
    "Aspartate": [
        {
            "id": "custom_Asp",
            "name": "Aspartate biosynthesis (transamination)",
            "definition": "K00812,K00811,K00813,K11358,K14454,K14455,K01744",
        },
    ],
    "Cysteine": [
        {"id": "M00021", "name": "Cysteine biosynthesis, serine pathway"},
        {"id": "M00338", "name": "Cysteine biosynthesis, homocysteine pathway"},
        {"id": "M00609", "name": "Cysteine biosynthesis, methionine pathway"},
    ],
    "Glutamate": [
        {
            "id": "custom_Glu_denovo",
            "name": "Glutamate de novo biosynthesis (GDH/GOGAT assimilation)",
            "definition": "K00260,K00261,K00262,K00264,(K00265+K00266),K00284",
        },
        {
            "id": "custom_Glu_transamination",
            "name": "Glutamate exchange (transamination)",
            "definition": "K00812,K00814",
        },
    ],
    "Glutamine": [
        {"id": "custom_Gln", "name": "Glutamine biosynthesis", "definition": "K01915"},
    ],
    "Glycine": [
        {"id": "M00621", "name": "Glycine synthase / cleavage system"},
        {
            "id": "custom_Gly_ser_shmt",
            "name": "Glycine biosynthesis from Serine (SHMT)",
            "definition": "K00600",
        },
        {
            "id": "custom_Gly_thr_degrad",
            "name": "Glycine biosynthesis (Threonine degradation pathway)",
            "definition": "K00060 K00639",
        },
        {
            "id": "custom_Gly_thr_aldolase",
            "name": "Glycine biosynthesis (Threonine via aldolase)",
            "definition": "K01620",
        },
        {
            "id": "custom_Gly_glyoxylate",
            "name": "Glycine biosynthesis (From glyoxylate transamination)",
            "definition": "K00830,K00827",
        },
        {
            "id": "custom_Gly_sarcosine_deh",
            "name": "Glycine biosynthesis (From sarcosine via dehydrogenase)",
            "definition": "K00314",
        },
        {
            "id": "custom_Gly_sarcosine_ox",
            "name": "Glycine biosynthesis (From sarcosine via multi-subunit oxidase)",
            "definition": "K00301,(K00302+K00303+K00304+K00305)",
        },
    ],
    "Histidine": [
        {
            "id": "custom_His_K01693",
            "name": "Histidine biosynthesis via K01693 (PRPP => histidine)",
            "definition": (
                "(K00765,K02502) ((K01523 K01496),K11755,K14152) (K01814,K24017) "
                "(K02501+K02500,K01663) K01693 K00817 "
                "(K04486,K05602,K18649,K28842) (K00013,K14152)"
            ),
        },
        {
            "id": "custom_His_K01089",
            "name": "Histidine biosynthesis via K01089 bifunctional (PRPP => histidine)",
            "definition": (
                "(K00765,K02502) ((K01523 K01496),K11755,K14152) (K01814,K24017) "
                "(K02501+K02500,K01663) K01089 K00817 (K00013,K14152)"
            ),
        },
    ],
    "Isoleucine": [
        {"id": "M00570", "name": "Isoleucine biosynthesis, threonine pathway"},
        {"id": "M00535", "name": "Isoleucine biosynthesis, pyruvate pathway"},
    ],
    "Leucine": [
        {"id": "M00432", "name": "Leucine biosynthesis"},
    ],
    "Lysine": [
        {"id": "M00016", "name": "Lysine biosynthesis, succinyl-DAP pathway"},
        {"id": "M00525", "name": "Lysine biosynthesis, acetyl-DAP pathway"},
        {"id": "M00526", "name": "Lysine biosynthesis, DAP dehydrogenase pathway"},
        {"id": "M00527", "name": "Lysine biosynthesis, DAP aminotransferase pathway"},
        {"id": "M00030", "name": "Lysine biosynthesis, AAA pathway"},
        {"id": "M00031", "name": "Lysine biosynthesis, mediated by LysW, 2-aminoadipate => lysine"},
        {"id": "M00433", "name": "Lysine biosynthesis, 2-oxoglutarate pathway"},
        {
            "id": "custom_Lys_LysW_strict",
            "name": "Lysine biosynthesis (LysW-mediated)",
            "definition": "K01655 K17450 K01705 K05824 K00838 K05826 K05827 K05828 K05829 K05830 K05831",
        },
    ],
    "Methionine": [
        {"id": "M00017", "name": "Methionine biosynthesis"},
        {
            "id": "custom_Met_alt",
            "name": "Methionine biosynthesis (alternative)",
            "definition": "K00641 (K01739,K01740) K00549",
        },
    ],
    "Phenylalanine": [
        {"id": "M00024", "name": "Phenylalanine biosynthesis, phenylpyruvate pathway"},
        {"id": "M00910", "name": "Phenylalanine biosynthesis, arogenate pathway"},
        {
            "id": "custom_M00024",
            "name": "Phenylalanine biosynthesis, phenylpyruvate pathway",
            "definition": "K04093 K04518 K00812",
        },
    ],
    "Proline": [
        {"id": "M00015", "name": "Proline biosynthesis, glutamate => proline"},
        {"id": "M00028", "name": "Proline biosynthesis, glutamate => ornithine => proline"},
        {
            "id": "custom_Pro_orn",
            "name": "Proline biosynthesis (from Ornithine)",
            "definition": "K00819,K00286",
        },
        {
            "id": "custom_Pro_arg_adi",
            "name": "Proline biosynthesis (Arginine => Proline via ADI/OCD)",
            "definition": "K01478 K00611 K01750",
        },
    ],
    "Serine": [
        {"id": "M00020", "name": "Serine biosynthesis"},
        {
            "id": "custom_Ser",
            "name": "Serine biosynthesis from Glycine (SHMT)",
            "definition": "K00600",
        },
    ],
    "Threonine": [
        {"id": "M00018", "name": "Threonine biosynthesis"},
    ],
    "Tryptophan": [
        {"id": "M00023", "name": "Tryptophan biosynthesis"},
    ],
    "Tyrosine": [
        {"id": "M00025", "name": "Tyrosine biosynthesis, HPP pathway"},
        {"id": "M00040", "name": "Tyrosine biosynthesis, arogenate pathway"},
        {
            "id": "custom_M00025",
            "name": "Alternative tyrosine biosynthesis, HPP pathway",
            "definition": "(((K01850,K04092,K14170,K04093,K04516,K06208,K06209) (K04517,K00211)),K14187) (K00812,K00832,K00838)",
        },
    ],
    "Valine": [
        {"id": "M00019", "name": "Valine/Isoleucine biosynthesis"},
    ],
}


# ── KEGG module definition parser ─────────────────────────────────────────────

def tokenize(definition: str) -> List[str]:
    """
    Tokenize a KEGG module definition string into meaningful tokens.
    
    Args:
        definition: KEGG module definition string
        
    Returns:
        List of tokens including K-numbers, operators, and parentheses
        
    Example:
        >>> tokenize("K00001,K00002 K00003")
        ['K00001', ',', 'K00002', ' ', 'K00003']
    """
    tokens = []
    i = 0
    s = definition.strip()
    
    while i < len(s):
        if s[i] in "(),+":
            tokens.append(s[i])
            i += 1
        elif s[i] == " ":
            tokens.append(" ")
            i += 1
            # Collapse consecutive spaces
            while i < len(s) and s[i] == " ":
                i += 1
        elif s[i] == "K":
            j = i
            while j < len(s) and (s[j].isalnum()):
                j += 1
            token = s[i:j]
            # Validate KO pattern
            if not re.match(r"^K\d{5}$", token):
                raise ValueError(f"Invalid KO ID format: {token}")
            tokens.append(token)
            i = j
        else:
            raise ValueError(f"Unexpected character '{s[i]}' at position {i}")
    
    return [t for t in tokens if t != ""]


class _Parser:
    """
    Recursive-descent parser for KEGG module definition syntax.

    Grammar (simplified):
        expr    := step (' ' step)*         -- sequential steps (AND across steps)
        step    := unit (',' unit)*          -- alternatives (OR)
        unit    := atom ('+' atom)*          -- subunit complex (AND)
        atom    := KO | '(' expr ')'
        KO      := /K\\d{5}/
    """

    def __init__(self, tokens: List[str]):
        self.tokens = tokens
        self.pos = 0

    def peek(self) -> Optional[str]:
        """Look at the next non-space token without consuming it."""
        while self.pos < len(self.tokens) and self.tokens[self.pos] == " ":
            self.pos += 1
        return self.tokens[self.pos] if self.pos < len(self.tokens) else None

    def consume(self, expected: Optional[str] = None) -> str:
        """Consume and return the next token, optionally checking its value."""
        while self.pos < len(self.tokens) and self.tokens[self.pos] == " ":
            self.pos += 1
        
        if self.pos >= len(self.tokens):
            raise ValueError("Unexpected end of input")
        
        tok = self.tokens[self.pos]
        if expected and tok != expected:
            raise ValueError(f"Expected '{expected}', got '{tok}' at position {self.pos}")
        
        self.pos += 1
        return tok

    def parse_expr(self) -> Dict[str, Any]:
        """
        Parse a full expression (sequence of steps = AND at step level).
        
        Returns:
            AST node representing the expression
        """
        steps = [self.parse_step()]
        
        while self.pos < len(self.tokens):
            # Check for space-separated step
            saved = self.pos
            # Skip spaces
            while self.pos < len(self.tokens) and self.tokens[self.pos] == " ":
                self.pos += 1
            
            if self.pos >= len(self.tokens) or self.tokens[self.pos] == ")":
                break
            
            try:
                step = self.parse_step()
                steps.append(step)
            except ValueError:
                # Restore position if parsing fails
                self.pos = saved
                break
        
        if len(steps) == 1:
            return steps[0]
        return {"type": "AND_STEPS", "steps": steps}

    def parse_step(self) -> Dict[str, Any]:
        """Parse a step: one or more alternatives separated by ','."""
        units = [self.parse_unit()]
        
        while self.pos < len(self.tokens) and self.tokens[self.pos] == ",":
            self.pos += 1  # consume ','
            units.append(self.parse_unit())
        
        if len(units) == 1:
            return units[0]
        return {"type": "OR", "options": units}

    def parse_unit(self) -> Dict[str, Any]:
        """Parse a unit: one or more atoms joined by '+'."""
        atoms = [self.parse_atom()]
        
        while self.pos < len(self.tokens) and self.tokens[self.pos] == "+":
            self.pos += 1  # consume '+'
            atoms.append(self.parse_atom())
        
        if len(atoms) == 1:
            return atoms[0]
        return {"type": "AND_COMPLEX", "subunits": atoms}

    def parse_atom(self) -> Dict[str, Any]:
        """Parse an atom: a KO number or a parenthesized expression."""
        tok = self.peek()
        
        if tok == "(":
            self.consume("(")
            inner = self.parse_expr()
            self.consume(")")
            return inner
        elif tok and re.match(r"K\d{5}", tok):
            self.pos += 1
            return {"type": "KO", "id": tok}
        else:
            raise ValueError(f"Unexpected token '{tok}' at position {self.pos}")


def parse_definition(definition: str) -> Dict[str, Any]:
    """
    Parse a KEGG module definition string into an AST.
    
    Args:
        definition: KEGG module definition string
        
    Returns:
        AST root node
        
    Raises:
        ValueError: If the definition contains invalid syntax
    """
    tokens = tokenize(definition)
    parser = _Parser(tokens)
    tree = parser.parse_expr()
    return tree


def evaluate_tree(tree: Dict[str, Any], present_kos: Set[str]) -> Tuple[bool, List[str], List[str]]:
    """
    Recursively evaluate a parsed definition tree against a set of present KOs.

    Args:
        tree: AST node from parse_definition
        present_kos: Set of KO IDs present in the genome

    Returns:
        Tuple of (satisfied, found_kos, missing_kos)
    """
    t = tree["type"]

    if t == "KO":
        ko = tree["id"]
        if ko in present_kos:
            return True, [ko], []
        return False, [], [ko]

    elif t == "AND_COMPLEX":
        # All subunits required
        all_found: List[str] = []
        all_missing: List[str] = []
        satisfied = True
        
        for sub in tree["subunits"]:
            ok, found, missing = evaluate_tree(sub, present_kos)
            all_found.extend(found)
            all_missing.extend(missing)
            if not ok:
                satisfied = False
        
        return satisfied, all_found, all_missing

    elif t == "OR":
        # Any single option suffices; pick the best (most KOs found)
        best_found: List[str] = []
        best_missing: List[str] = []
        best_ok = False
        
        for opt in tree["options"]:
            ok, found, missing = evaluate_tree(opt, present_kos)
            if ok and not best_ok:
                best_ok, best_found, best_missing = ok, found, missing
            elif (not best_ok) and len(found) > len(best_found):
                best_found, best_missing = found, missing
        
        return best_ok, best_found, best_missing

    elif t == "AND_STEPS":
        # Every step must be satisfied
        all_found: List[str] = []
        all_missing: List[str] = []
        satisfied = True
        
        for step in tree["steps"]:
            ok, found, missing = evaluate_tree(step, present_kos)
            all_found.extend(found)
            all_missing.extend(missing)
            if not ok:
                satisfied = False
        
        return satisfied, all_found, all_missing

    raise ValueError(f"Unknown tree node type: {t}")


def count_steps(tree: Dict[str, Any]) -> int:
    """
    Count the true number of enzymatic steps in a definition tree.

    For OR nodes the deepest (most-steps) branch is used, because that
    represents the full enzymatic complexity of the pathway. A bifunctional
    enzyme that satisfies an OR branch with fewer individual KOs still covers
    all the steps counted on the longer branch.

    Examples
    --------
    ``(((A,B,C) (D,E)),K14170) (K00832,K00838)``

    The first OR has two options:
      • ``(A,B,C) (D,E)``  → 2 sub-steps
      • ``K14170``         → 1 KO (bifunctional, covers both sub-steps)

    max(2, 1) = 2 steps for that OR, plus 1 for the aminotransferase = **3 total**.

    Args:
        tree: AST node from parse_definition

    Returns:
        Total number of enzymatic steps in the pathway
    """
    t = tree["type"]
    
    if t == "AND_STEPS":
        return sum(count_steps(s) for s in tree["steps"])
    elif t == "OR":
        # Take the deepest path — reflects true pathway complexity
        return max(count_steps(opt) for opt in tree["options"])
    elif t in ("KO", "AND_COMPLEX"):
        return 1
    return 1


def evaluate_steps(tree: Dict[str, Any], present_kos: Set[str]) -> Tuple[int, int, List[str], List[str]]:
    """
    Evaluate per-step completeness using depth-aware step counting.

    For OR nodes:
      - Find the best-satisfied option.
      - If that option is complete, credit *all* steps for this OR node
        (a bifunctional enzyme gets full credit even though it is one KO).
      - If no option is complete, credit the partial progress of the best
        partially-satisfied option.

    Args:
        tree: AST node from parse_definition
        present_kos: Set of KO IDs present in the genome

    Returns:
        Tuple of (steps_present, total_steps, found_kos, missing_kos)
    """
    t = tree["type"]
    total = count_steps(tree)

    if t == "KO":
        ok = tree["id"] in present_kos
        return (1 if ok else 0), 1, ([tree["id"]] if ok else []), ([] if ok else [tree["id"]])

    elif t == "AND_COMPLEX":
        ok, found, missing = evaluate_tree(tree, present_kos)
        return (1 if ok else 0), 1, found, missing

    elif t == "AND_STEPS":
        present = 0
        all_found: List[str] = []
        all_missing: List[str] = []
        
        for step in tree["steps"]:
            sp, _, f, m = evaluate_steps(step, present_kos)
            present += sp
            all_found.extend(f)
            all_missing.extend(m)
        
        return present, total, all_found, all_missing

    elif t == "OR":
        # First pass: look for a fully satisfied option
        for opt in tree["options"]:
            ok, found, missing = evaluate_tree(opt, present_kos)
            if ok:
                # Bifunctional / shortcut enzyme: credit ALL steps for this node
                return total, total, found, missing

        # Second pass: no option fully satisfied — find best partial match.
        # Initialize with the first option so that even when every option has
        # sp=0 (nothing found at all), the missing KOs are still reported
        # instead of being silently dropped.
        first_sp, _, first_f, first_m = evaluate_steps(tree["options"][0], present_kos)
        best_sp, best_found, best_missing = first_sp, first_f, first_m
        
        for opt in tree["options"][1:]:
            sp, _, f, m = evaluate_steps(opt, present_kos)
            if sp > best_sp:
                best_sp, best_found, best_missing = sp, f, m
        
        return best_sp, total, best_found, best_missing

    return 0, total, [], []


# ── KEGG REST API helper ───────────────────────────────────────────────────────

_module_cache: Dict[str, Optional[str]] = {}

def fetch_module_definition(module_id: str, config: Config = None) -> Optional[str]:
    """
    Fetch a KEGG module definition string from the KEGG REST API.
    
    Args:
        module_id: KEGG module ID (e.g., "M00016")
        config: Configuration object with API settings
        
    Returns:
        Definition string or None if the module cannot be retrieved
        
    Example:
        >>> fetch_module_definition("M00016")
        'K01715 K01714 K01716 (K01717,K01718) ...'
    """
    if config is None:
        config = Config()
    
    if module_id in _module_cache:
        return _module_cache[module_id]

    url = f"https://rest.kegg.jp/get/{module_id}"
    
    for attempt in range(config.max_retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Python-KEGG-Client/1.0"})
            with urllib.request.urlopen(req, timeout=config.api_timeout) as resp:
                text = resp.read().decode("utf-8")
            
            # Extract the DEFINITION field
            match = re.search(r"^DEFINITION\s+(.+?)(?=^\S|\Z)", text, re.MULTILINE | re.DOTALL)
            if match:
                # Collapse multi-line definitions
                defn = re.sub(r"\s+", " ", match.group(1)).strip()
                _module_cache[module_id] = defn
                return defn
            else:
                print(f"  [WARN] No DEFINITION field found for {module_id}")
                
        except urllib.error.URLError as e:
            if attempt < config.max_retries - 1:
                delay = config.retry_delay * (attempt + 1)
                print(f"  [INFO] API call failed for {module_id} (attempt {attempt + 1}/{config.max_retries}), "
                      f"retrying in {delay:.1f}s... Error: {e}")
                time.sleep(delay)
            else:
                print(f"  [ERROR] Failed to fetch {module_id} after {config.max_retries} attempts: {e}")
                
        except Exception as e:
            print(f"  [ERROR] Unexpected error fetching {module_id}: {e}")
            if attempt < config.max_retries - 1:
                time.sleep(config.retry_delay)
            else:
                break
    
    _module_cache[module_id] = None
    return None


# ── Core analyzer ─────────────────────────────────────────────────────────────

class ModuleAnalyzer:
    """
    Analyzes GhostKOALA KO annotations against AA_MODULES using KEGG
    module syntax. Fetches definitions for official KEGG modules (M#####)
    automatically via the KEGG REST API.
    """

    def __init__(self, fetch_remote: bool = True, config: Config = None):
        """
        Initialize the analyzer.
        
        Args:
            fetch_remote: Whether to fetch module definitions from KEGG API
            config: Configuration object
        """
        self.annotated_kos: Set[str] = set()
        self.gene_ko_map: Dict[str, str] = {}
        self.fetch_remote = fetch_remote
        self.modules = AA_MODULES  # the full AA_MODULES dict
        self.config = config or Config()

    # ── Input loading ──────────────────────────────────────────────────────

    def validate_ko_id(self, ko_id: str) -> bool:
        """
        Validate that a KO ID follows the K##### pattern.
        
        Args:
            ko_id: KO ID to validate
            
        Returns:
            True if valid, False otherwise
        """
        return bool(re.match(r"^K\d{5}$", ko_id))

    def load_ghostkoala_results(self, filepath: str) -> Tuple[int, int]:
        """
        Load a GhostKOALA tab-delimited annotation file.

        Expected columns: gene_id <TAB> ko_id [<TAB> definition ...]
        Lines starting with '#' are treated as comments.
        
        Args:
            filepath: Path to GhostKOALA output file
            
        Returns:
            Tuple of (gene_count, unique_ko_count)
            
        Raises:
            FileNotFoundError: If the file doesn't exist
            ValueError: If the file format is invalid
        """
        print(f"Loading GhostKOALA results from: {filepath}")
        gene_count = 0
        skipped_invalid = 0
        
        try:
            with open(filepath, "r", encoding="utf-8") as fh:
                for line_num, line in enumerate(fh, 1):
                    line = line.strip()
                    if not line or line.startswith("#"):
                        continue
                    
                    parts = line.split("\t")
                    if len(parts) < 2:
                        print(f"  [WARN] Line {line_num}: Skipping - insufficient columns ({len(parts)} < 2)")
                        continue
                    
                    gene_id = parts[0]
                    ko_raw = parts[1]
                    
                    # Extract KO ID (handle potential extra text like 'K00812 [EC:2.6.1.1]')
                    m = re.search(r"K\d{5}", ko_raw)
                    if not m:
                        print(f"  [WARN] Line {line_num}: No valid KO ID found in '{ko_raw}'")
                        skipped_invalid += 1
                        continue
                    
                    ko_id = m.group()
                    
                    # Validate KO format
                    if not self.validate_ko_id(ko_id):
                        print(f"  [WARN] Line {line_num}: Invalid KO ID format: {ko_id}")
                        skipped_invalid += 1
                        continue
                    
                    self.gene_ko_map[gene_id] = ko_id
                    self.annotated_kos.add(ko_id)
                    gene_count += 1
                    
        except FileNotFoundError:
            print(f"Error: File not found: {filepath}")
            sys.exit(1)
        except Exception as exc:
            print(f"Error loading file: {exc}")
            sys.exit(1)

        unique_kos = len(self.annotated_kos)
        print(f"Loaded {gene_count} gene annotations, {unique_kos} unique KO numbers.")
        if skipped_invalid > 0:
            print(f"  [WARN] Skipped {skipped_invalid} invalid entries.")
        
        return gene_count, unique_kos

    # ── Definition resolution ──────────────────────────────────────────────

    def _resolve_definition(self, module: Dict[str, Any]) -> Optional[str]:
        """
        Return the KEGG module definition string for a module entry.
        
        For official modules (M#####) without an inline definition,
        fetches from the KEGG REST API.
        
        Args:
            module: Module dictionary with 'id', 'name', and optionally 'definition'
            
        Returns:
            Definition string or None if not available
        """
        if "definition" in module:
            return module["definition"]

        mid = module["id"]
        if re.match(r"M\d{5}", mid):
            if self.fetch_remote:
                defn = fetch_module_definition(mid, self.config)
                if defn:
                    return defn
                else:
                    print(f"  [WARN] Could not fetch definition for {mid} - skipping.")
            else:
                print(f"  [INFO] Remote fetch disabled; no definition for {mid} - skipping.")
        else:
            print(f"  [WARN] Custom module {mid} has no inline definition - skipping.")
        
        return None

    # ── Analysis ───────────────────────────────────────────────────────────

    def analyze_module(self, amino_acid: str, module: Dict[str, Any]) -> Dict[str, Any]:
        """
        Analyze a single module entry and return a result dict.
        
        Args:
            amino_acid: Name of the amino acid
            module: Module dictionary with id, name, and definition
            
        Returns:
            Dictionary with analysis results
        """
        mid = module["id"]
        name = module["name"]

        defn = self._resolve_definition(module)
        if defn is None:
            return {
                "module_id": mid,
                "module_name": name,
                "definition": None,
                "status": "no_definition",
                "complete": False,
                "steps_present": 0,
                "steps_total": 0,
                "completeness_pct": 0.0,
                "found_kos": [],
                "missing_kos": [],
            }

        try:
            tree = parse_definition(defn)
        except ValueError as exc:
            return {
                "module_id": mid,
                "module_name": name,
                "definition": defn,
                "status": f"parse_error: {exc}",
                "complete": False,
                "steps_present": 0,
                "steps_total": 0,
                "completeness_pct": 0.0,
                "found_kos": [],
                "missing_kos": [],
            }
        except Exception as exc:
            return {
                "module_id": mid,
                "module_name": name,
                "definition": defn,
                "status": f"unexpected_error: {exc}",
                "complete": False,
                "steps_present": 0,
                "steps_total": 0,
                "completeness_pct": 0.0,
                "found_kos": [],
                "missing_kos": [],
            }

        steps_present, steps_total, found, missing = evaluate_steps(tree, self.annotated_kos)
        complete, _, _ = evaluate_tree(tree, self.annotated_kos)
        pct = (steps_present / steps_total * 100) if steps_total > 0 else 0.0

        return {
            "module_id": mid,
            "module_name": name,
            "definition": defn,
            "status": "complete" if complete else "incomplete",
            "complete": complete,
            "steps_present": steps_present,
            "steps_total": steps_total,
            "completeness_pct": round(pct, 1),
            "found_kos": sorted(set(found)),
            "missing_kos": sorted(set(missing)),
        }

    def analyze_amino_acid(self, amino_acid: str) -> Dict[str, Any]:
        """
        Analyze all modules for one amino acid.
        
        Args:
            amino_acid: Name of the amino acid to analyze
            
        Returns:
            Dictionary with analysis results for all modules of that amino acid
        """
        modules = self.modules.get(amino_acid, [])
        results = []
        
        for mod in modules:
            results.append(self.analyze_module(amino_acid, mod))

        # Roll-up: AA is "covered" if at least one module is complete
        any_complete = any(r["complete"] for r in results)
        best = max(results, key=lambda r: r["completeness_pct"]) if results else None

        return {
            "amino_acid": amino_acid,
            "covered": any_complete,
            "best_completeness_pct": best["completeness_pct"] if best else 0.0,
            "best_module": best["module_id"] if best else None,
            "modules": results,
        }

    def analyze_all(self) -> Dict[str, Any]:
        """
        Analyze all amino acids in AA_MODULES.
        
        Returns:
            Dictionary mapping amino acid names to their analysis results
        """
        results = {}
        total = len(self.modules)
        
        print(f"\nAnalyzing {total} amino acids...")
        
        for idx, aa in enumerate(self.modules, 1):
            print(f"  [{idx}/{total}] Analyzing {aa} ...")
            results[aa] = self.analyze_amino_acid(aa)
        
        return results

    # ── Export ─────────────────────────────────────────────────────────────

    def export_results(self, results: Dict[str, Any], output_file: str, fmt: str = "json") -> None:
        """
        Export analysis results to a file.
        
        Args:
            results: Analysis results dictionary
            output_file: Path to output file
            fmt: Output format ('json', 'tsv', or 'text')
        """
        # Create output directory if it doesn't exist
        output_path = Path(output_file)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        if fmt == "json":
            with open(output_file, "w", encoding="utf-8") as fh:
                json.dump(results, fh, indent=2, sort_keys=True)

        elif fmt == "tsv":
            with open(output_file, "w", encoding="utf-8") as fh:
                fh.write(
                    "Amino_Acid\tModule_ID\tModule_Name\tStatus\t"
                    "Steps_Present\tSteps_Total\tCompleteness_%\t"
                    "Found_KOs\tMissing_KOs\n"
                )
                for aa, aa_data in results.items():
                    for mod in aa_data["modules"]:
                        fh.write(
                            f"{aa}\t{mod['module_id']}\t{mod['module_name']}\t"
                            f"{mod['status']}\t{mod['steps_present']}\t"
                            f"{mod['steps_total']}\t{mod['completeness_pct']}\t"
                            f"{','.join(mod['found_kos'])}\t"
                            f"{','.join(mod['missing_kos'])}\n"
                        )

        elif fmt == "text":
            with open(output_file, "w", encoding="utf-8") as fh:
                fh.write("=" * 80 + "\n")
                fh.write("AMINO ACID BIOSYNTHESIS PATHWAY ANALYSIS\n")
                fh.write(f"Generated: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
                fh.write("=" * 80 + "\n")
                
                for aa, aa_data in results.items():
                    covered = "[✓ COVERED]" if aa_data["covered"] else "[✗ NOT COVERED]"
                    fh.write("\n" + "-" * 80 + "\n")
                    fh.write(f"  {aa.upper():<20} {covered}  "
                            f"(best module: {aa_data['best_completeness_pct']:.0f}%)\n")
                    fh.write("-" * 80 + "\n")
                    
                    for mod in aa_data["modules"]:
                        status_sym = "[✓]" if mod["complete"] else "[ ]"
                        fh.write(
                            f"  {status_sym} [{mod['module_id']}] {mod['module_name']}\n"
                            f"    Completeness : {mod['completeness_pct']:.1f}%  "
                            f"({mod['steps_present']}/{mod['steps_total']} steps)\n"
                        )
                        if mod.get("definition"):
                            # Truncate long definitions for readability
                            defn = mod['definition']
                            if len(defn) > 100:
                                defn = defn[:97] + "..."
                            fh.write(f"    Definition   : {defn}\n")
                        if mod.get("found_kos"):
                            fh.write(f"    Found KOs    : {', '.join(mod['found_kos'][:10])}")
                            if len(mod['found_kos']) > 10:
                                fh.write(f" (+{len(mod['found_kos'])-10} more)")
                            fh.write("\n")
                        if mod.get("missing_kos"):
                            fh.write(f"    Missing KOs  : {', '.join(mod['missing_kos'][:10])}")
                            if len(mod['missing_kos']) > 10:
                                fh.write(f" (+{len(mod['missing_kos'])-10} more)")
                            fh.write("\n")
                        if mod["status"].startswith("parse_error") or mod["status"].startswith("unexpected_error"):
                            fh.write(f"    *** {mod['status']} ***\n")
                        fh.write("\n")
                
                fh.write("=" * 80 + "\n")
                fh.write("LEGEND:\n")
                fh.write("  [✓] Complete pathway module\n")
                fh.write("  [ ] Incomplete pathway module\n")
                fh.write("  [✓ COVERED] At least one complete module found\n")
                fh.write("  [✗ NOT COVERED] No complete modules found\n")
                fh.write("=" * 80 + "\n")

        else:
            raise ValueError(f"Unsupported output format: {fmt}")

        print(f"Results exported to: {output_file}")

    # ── Summary ────────────────────────────────────────────────────────────

    @staticmethod
    def print_summary(results: Dict[str, Any]) -> None:
        """
        Print a summary of analysis results to the console.
        
        Args:
            results: Analysis results dictionary
        """
        print("\n" + "=" * 80)
        print("SUMMARY -- Amino Acid Biosynthesis Coverage")
        print("=" * 80)
        print(f"  {'Amino Acid':<18} {'Covered':<10} {'Best Module':<25} {'Completeness':>12}")
        print(f"  {'-'*18:<18} {'-'*7:<10} {'-'*11:<25} {'-'*12:>12}")
        
        for aa, data in results.items():
            cov = "YES" if data["covered"] else "no"
            best = data["best_module"] or "-"
            pct = f"{data['best_completeness_pct']:.1f}%"
            print(f"  {aa:<18} {cov:<10} {best:<25} {pct:>12}")
        
        covered = sum(1 for d in results.values() if d["covered"])
        total = len(results)
        print(f"\n  {covered}/{total} amino acids have at least one complete biosynthesis module.")
        print(f"  Overall coverage: {(covered/total*100):.1f}%")
        print("=" * 80)


# ── CLI ────────────────────────────────────────────────────────────────────────

def main() -> None:
    """Main entry point for command-line interface."""
    parser = argparse.ArgumentParser(
        description="Analyze GhostKOALA results for amino acid biosynthesis modules (KEGG syntax)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Full analysis, text report
  python amino_acid_pathway_analyzer.py -i ghostkoala_results.txt -o report.txt -f text

  # TSV for spreadsheet import
  python amino_acid_pathway_analyzer.py -i results.txt -o output.tsv -f tsv

  # JSON (structured)
  python amino_acid_pathway_analyzer.py -i results.txt -o output.json -f json

  # Only selected amino acids
  python amino_acid_pathway_analyzer.py -i results.txt -o out.txt -f text -a Lysine,Histidine

  # Disable remote KEGG API fetching (offline mode)
  python amino_acid_pathway_analyzer.py -i results.txt -o out.json --no-fetch

  # List supported amino acids
  python amino_acid_pathway_analyzer.py --list
  
  # Custom API settings
  python amino_acid_pathway_analyzer.py -i results.txt -o out.txt --api-timeout 30 --max-retries 5
        """,
    )
    
    # Required arguments
    parser.add_argument("-i", "--input", help="GhostKOALA annotation file (tab-delimited)")
    parser.add_argument("-o", "--output", help="Output file path")
    
    # Optional arguments
    parser.add_argument(
        "-f", "--format", choices=["json", "tsv", "text"], default="text",
        help="Output format (default: text)"
    )
    parser.add_argument(
        "-a", "--amino-acids",
        help="Comma-separated list of amino acids to analyse (default: all)"
    )
    parser.add_argument(
        "--no-fetch", action="store_true",
        help="Disable remote KEGG API calls (modules without inline definitions will be skipped)"
    )
    parser.add_argument(
        "--list", action="store_true",
        help="List all supported amino acids and their modules, then exit"
    )
    
    # Advanced configuration
    parser.add_argument(
        "--api-timeout", type=int, default=10,
        help="Timeout in seconds for KEGG API calls (default: 10)"
    )
    parser.add_argument(
        "--max-retries", type=int, default=3,
        help="Maximum number of retries for API calls (default: 3)"
    )
    parser.add_argument(
        "--retry-delay", type=float, default=1.0,
        help="Base delay in seconds between retries (default: 1.0)"
    )

    args = parser.parse_args()
    
    # Create configuration
    config = Config(
        api_timeout=args.api_timeout,
        max_retries=args.max_retries,
        retry_delay=args.retry_delay
    )
    
    # Initialize analyzer
    analyzer = ModuleAnalyzer(fetch_remote=not args.no_fetch, config=config)

    # Handle --list option
    if args.list:
        print("\nSupported amino acids and modules:")
        print("=" * 80)
        for aa, mods in AA_MODULES.items():
            print(f"\n{aa}:")
            for m in mods:
                src = "inline" if "definition" in m else "KEGG API"
                has_def = "✓" if ("definition" in m or src == "KEGG API") else "✗"
                print(f"  [{has_def}] [{m['id']}]  {m['name']}  ({src})")
        print("\n" + "=" * 80)
        print("NOTE: Modules marked with [✓] have definitions available.")
        return

    # Validate required arguments
    if not args.input or not args.output:
        parser.print_help()
        print("\nError: Both --input and --output are required when not using --list")
        sys.exit(1)
    
    # Check if input file exists
    if not Path(args.input).exists():
        print(f"Error: Input file not found: {args.input}")
        sys.exit(1)

    # Load annotations
    analyzer.load_ghostkoala_results(args.input)

    # Filter amino acids if requested
    if args.amino_acids:
        requested = [a.strip().capitalize() for a in args.amino_acids.split(",")]
        unknown = [a for a in requested if a not in AA_MODULES]
        if unknown:
            print(f"Warning: Unknown amino acid(s): {', '.join(unknown)}")
            print(f"Available amino acids: {', '.join(AA_MODULES.keys())}")
        
        analyzer.modules = {aa: AA_MODULES[aa] for aa in requested if aa in AA_MODULES}
        
        if not analyzer.modules:
            print("Error: No valid amino acids selected. Exiting.")
            sys.exit(1)

    # Run analysis
    print("\nStarting analysis...")
    results = analyzer.analyze_all()

    # Export results
    analyzer.export_results(results, args.output, args.format)
    
    # Print summary
    analyzer.print_summary(results)


if __name__ == "__main__":
    main()