# -*- coding: utf-8 -*-
"""
lineage_record.py
=================

    EVERY RESULT KNOWS WHERE IT CAME FROM
    -------------------------------------
    A number in a paper is the last link of a chain: observations were
    downloaded, a model was chosen, a fit was run, a figure was drawn.
    This file is a small data model for that chain.

    A PRODUCT is anything the project makes or receives: a table of
    observations, a set of model settings, an estimated orbit, a figure.
    Each product records

        its identifier       a short name that occurs only once
        its kind             what sort of thing it is
        its fingerprint      the SHA-256 checksum of its file, or of its
                             settings when it has no file
        its parameters       the settings that produced it
        its parents          the products it was derived from

    A LINEAGE RECORD is the list of all products of one run, with the
    versions of the software that ran. It is written as XML, and the
    schema in schema/lineage_record.xsd states its form, so that any
    program in any language can check and read it.

What the record makes possible
------------------------------
    verify      recompute the fingerprint of every file and compare it
                with the record. A product whose file changed is reported
                as CHANGED; every product derived from it, directly or
                through other products, is reported as OUT OF DATE.
    ancestry    for any product, the complete list of what it rests on.

    The idea is that of the Astro-WISE information system, where every
    data product keeps the link to the products and settings it was made
    from (Begeman et al. 2013, Experimental Astronomy 35, 1). Here it is
    reduced to what one orbit fit needs.

Author : Stefania Ursica
Year   : 2026
"""

import datetime
import hashlib
import importlib
import os
import platform
import shutil
import subprocess
import xml.etree.ElementTree as ElementTree
from dataclasses import dataclass, field

SCHEMA_VERSION = 1

STATE_UNCHANGED = "unchanged"
STATE_CHANGED = "CHANGED"
STATE_MISSING = "MISSING"
STATE_OUT_OF_DATE = "OUT OF DATE"


def sha256_of_file(file_name):
    """Checksum of the bytes of a file, as 64 hexadecimal digits."""
    digest = hashlib.sha256()
    with open(file_name, "rb") as content:
        for block in iter(lambda: content.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_of_parameters(parameters):
    """Checksum of a set of parameters, written as one "name=value" line each, in order."""
    text = "".join("%s=%s\n" % (name, value) for name, value in parameters.items())
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def versions_of_software(library_names):
    """
    Versions of Python and of the named libraries, as a dictionary.
    A library that is not installed is recorded as "not installed".
    """
    versions = {"python": platform.python_version()}
    for name in library_names:
        try:
            versions[name] = str(getattr(importlib.import_module(name), "__version__", "unknown"))
        except ImportError:
            versions[name] = "not installed"
    return versions


@dataclass
class Product:
    """
    One thing the project made or received.

    Attributes
    ----------
    identifier : str
        Short name, lower case letters, digits and underscores, unique
        in its record.
    kind : str
        What sort of thing it is, in plain words ("observation table").
    description : str
        One or two sentences for a reader who sees the record alone.
    sha256 : str
        Fingerprint of the file, or of the parameters when file is None.
    file : str or None
        Path of the file, relative to the folder the record describes.
    parameters : dict of str to str
        The settings that produced the product, in a fixed order.
    derived_from : list of str
        Identifiers of the products this one was made from.
    """
    identifier: str
    kind: str
    description: str
    sha256: str
    file: str = None
    parameters: dict = field(default_factory=dict)
    derived_from: list = field(default_factory=list)


@dataclass
class StateOfProduct:
    """Verdict of a verification: the product, its state, and the reason in words."""
    identifier: str
    state: str
    reason: str


@dataclass
class LineageRecord:
    """All products of one run and the software that made them."""
    title: str
    created: str = ""
    software: dict = field(default_factory=dict)
    products: list = field(default_factory=list)

    def __post_init__(self):
        if not self.created:
            now = datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)
            self.created = now.strftime("%Y-%m-%dT%H:%M:%SZ")

    # ---- building --------------------------------------------------------

    def _add(self, product):
        if any(existing.identifier == product.identifier for existing in self.products):
            raise ValueError("the record already holds a product named \"%s\"" % product.identifier)
        known = {existing.identifier for existing in self.products}
        for parent in product.derived_from:
            if parent not in known:
                raise ValueError("product \"%s\" names the parent \"%s\", which is not in the "
                                 "record yet; parents are added before their children"
                                 % (product.identifier, parent))
        self.products.append(product)
        return product

    def add_file_product(self, identifier, kind, description, file_name, base_folder=".",
                         parameters=None, derived_from=()):
        """
        Add a product that exists as a file. The fingerprint is computed
        from the file as it is now.

        file_name is given relative to base_folder, the folder that the
        whole record describes (the top folder of the project).
        """
        fingerprint = sha256_of_file(os.path.join(base_folder, file_name))
        return self._add(Product(identifier, kind, description, fingerprint,
                                 file=file_name.replace(os.sep, "/"),
                                 parameters={name: str(value) for name, value in (parameters or {}).items()},
                                 derived_from=list(derived_from)))

    def add_settings_product(self, identifier, kind, description, parameters, derived_from=()):
        """Add a product that consists of settings only; its fingerprint is that of the settings."""
        as_text = {name: str(value) for name, value in parameters.items()}
        return self._add(Product(identifier, kind, description, sha256_of_parameters(as_text),
                                 parameters=as_text, derived_from=list(derived_from)))

    # ---- questions -------------------------------------------------------

    def product(self, identifier):
        for candidate in self.products:
            if candidate.identifier == identifier:
                return candidate
        raise KeyError("the record holds no product named \"%s\"" % identifier)

    def ancestors_of(self, identifier):
        """Everything a product rests on, nearest parents first, each named once."""
        found = []
        waiting = list(self.product(identifier).derived_from)
        while waiting:
            parent = waiting.pop(0)
            if parent not in found:
                found.append(parent)
                waiting.extend(self.product(parent).derived_from)
        return found

    def verify(self, base_folder="."):
        """
        Compare every product with what is on disk now.

        Returns
        -------
        list of StateOfProduct, in the order of the record
            unchanged     the fingerprint is the recorded one, and so is
                          that of everything the product rests on
            CHANGED       the file, or the settings, differ from the record
            MISSING       the file is not there
            OUT OF DATE   the product itself is as recorded, but something
                          it was derived from is changed, missing or out
                          of date, so it no longer follows from its inputs
        """
        states = {}
        for product in self.products:                      # parents always come first
            if product.file is None:
                now = sha256_of_parameters(product.parameters)
                own = (STATE_UNCHANGED, "settings as recorded") if now == product.sha256 else \
                      (STATE_CHANGED, "the settings in the record no longer match their fingerprint")
            else:
                path = os.path.join(base_folder, product.file)
                if not os.path.exists(path):
                    own = (STATE_MISSING, "the file %s does not exist" % product.file)
                elif sha256_of_file(path) == product.sha256:
                    own = (STATE_UNCHANGED, "file as recorded")
                else:
                    own = (STATE_CHANGED, "the file %s differs from the recorded fingerprint" % product.file)

            if own[0] == STATE_UNCHANGED:
                spoiled = [parent for parent in product.derived_from
                           if states[parent].state != STATE_UNCHANGED]
                if spoiled:
                    own = (STATE_OUT_OF_DATE, "derived from %s, which is %s"
                           % (", ".join("%s (%s)" % (parent, states[parent].state) for parent in spoiled),
                              "no longer as recorded"))
            states[product.identifier] = StateOfProduct(product.identifier, own[0], own[1])
        return [states[product.identifier] for product in self.products]

    # ---- XML -------------------------------------------------------------

    def write_xml(self, file_name):
        """Write the record as XML in the form of schema/lineage_record.xsd."""
        root = ElementTree.Element("lineageRecord", {"schemaVersion": str(SCHEMA_VERSION),
                                                     "title": self.title, "created": self.created})
        software = ElementTree.SubElement(root, "software")
        for name, version in self.software.items():
            ElementTree.SubElement(software, "component", {"name": name, "version": version})
        for product in self.products:
            attributes = {"id": product.identifier, "kind": product.kind}
            if product.file is not None:
                attributes["file"] = product.file
            attributes["sha256"] = product.sha256
            element = ElementTree.SubElement(root, "product", attributes)
            ElementTree.SubElement(element, "description").text = product.description
            for name, value in product.parameters.items():
                ElementTree.SubElement(element, "parameter", {"name": name, "value": value})
            for parent in product.derived_from:
                ElementTree.SubElement(element, "derivedFrom", {"product": parent})
        ElementTree.indent(root, space="  ")
        ElementTree.ElementTree(root).write(file_name, encoding="UTF-8", xml_declaration=True)

    @classmethod
    def read_xml(cls, file_name):
        """Read a record back from XML. Products are added through the same checks as when building."""
        root = ElementTree.parse(file_name).getroot()
        if root.tag != "lineageRecord":
            raise ValueError("%s is not a lineage record: its outermost element is <%s>"
                             % (file_name, root.tag))
        record = cls(title=root.get("title"), created=root.get("created"),
                     software={component.get("name"): component.get("version")
                               for component in root.find("software")})
        for element in root.findall("product"):
            record._add(Product(
                identifier=element.get("id"), kind=element.get("kind"),
                description=element.findtext("description"), sha256=element.get("sha256"),
                file=element.get("file"),
                parameters={parameter.get("name"): parameter.get("value")
                            for parameter in element.findall("parameter")},
                derived_from=[parent.get("product") for parent in element.findall("derivedFrom")]))
        return record


def check_against_schema(record_file, schema_file):
    """
    Check an XML record against the schema with the program xmllint.

    Returns
    -------
    verdict : bool or None
        True when the record has the form the schema states, False when
        it does not, None when xmllint is not installed on this computer.
    message : str
        What xmllint said, or the reason no check was made.
    """
    xmllint = shutil.which("xmllint")
    if xmllint is None:
        return None, "the program xmllint is not installed, so the form of the record was not checked"
    outcome = subprocess.run([xmllint, "--noout", "--schema", schema_file, record_file],
                             capture_output=True, text=True)
    return outcome.returncode == 0, (outcome.stderr or outcome.stdout).strip()
