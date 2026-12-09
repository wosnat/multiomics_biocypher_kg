from __future__ import annotations
from pathlib import Path
from contextlib import ExitStack
import json

from multiomics_kg.utils.curie_utils import normalize_curie
from tqdm import tqdm
from time import time

import pandas as pd
import numpy as np

import h5py
import os

from enum import Enum, EnumMeta, auto
from typing import Union, Literal

from biocypher._logger import logger

from pydantic import BaseModel, DirectoryPath, FilePath, validate_call

logger.debug(f"Loading module {__name__}.")


ENZYME_DAT_URL = "https://ftp.expasy.org/databases/enzyme/enzyme.dat"


def enzyme_dat_descriptions(enzyme_dat_text: str) -> dict[str, str]:
    """``{ec: description}`` from Expasy ``enzyme.dat``, joining continuation ``DE`` lines.

    pypath's ``expasy_enzymes`` keeps only the last ``DE`` line of an entry, so a long
    "Transferred entry: 1.7.1.1, ... and\nDE   1.9.6.1." is stored as "1.9.6.1" and the
    entry is neither recognised as transferred nor remapped by ``normalize_ec``.
    """
    out: dict[str, str] = {}
    ec, parts = None, []
    for line in enzyme_dat_text.splitlines():
        if line.startswith("ID   "):
            ec, parts = line[5:].strip(), []
        elif line.startswith("DE   ") and ec:
            parts.append(line[5:].strip())
        elif line.startswith("//"):
            if ec and parts:
                # Expasy wraps long names at hyphens ("glycine-" / "betaine-forming"),
                # so a line ending in "-" continues the word without a space.
                text = parts[0]
                for p in parts[1:]:
                    text += p if text.endswith("-") else " " + p
                out[ec] = text.strip(". ")
            ec, parts = None, []
    return out


def repair_truncated_descriptions(enzymes: dict, ec_dict: dict, descriptions: dict[str, str]) -> list[str]:
    """Restore descriptions pypath truncated to their last line, in place.

    Only entries whose stored ``de`` is the tail of the full ``DE`` text are touched, so
    applying it to an older cache does not pull in other upstream changes. Entries that
    turn out to be transferred or deleted are removed from the hierarchy's ``entries``
    lists (they are not current EC numbers). Returns the repaired EC numbers.
    """
    repaired = []
    for ec, info in enzymes.items():
        full = descriptions.get(ec)
        de = info.get("de", "")
        if full and full != de and full.endswith(de):
            info["de"] = full
            repaired.append(ec)
    obsolete = {ec for ec in repaired if enzymes[ec]["de"].startswith(("Transferred entry", "Deleted"))}

    def _prune(node):
        if isinstance(node, dict):
            if isinstance(node.get("entries"), list):
                node["entries"] = [e for e in node["entries"] if e not in obsolete]
            for v in node.values():
                _prune(v)
    _prune(ec_dict)
    return sorted(repaired)


class ECEnumMeta(EnumMeta):
    def __contains__(cls, item):
        return item in cls.__members__.keys()

# Expasy EC number file format:
#    ID  Identification                         (Begins each entry; 1 per entry)
#    DE  Description (official name)            (>=1 per entry)
#    AN  Alternate name(s)                      (>=0 per entry)
#    CA  Catalytic activity                     (>=1 per entry)
#    CC  Comments                               (>=0 per entry)
#    PR  Cross-references to PROSITE            (>=0 per entry)
#    DR  Cross-references to Swiss-Prot         (>=0 per entry)
#    //  Termination line                       (Ends each entry; 1 per entry)

class ECNodeField(Enum, metaclass=ECEnumMeta):
    NAME = "name"
    ALTERNATE_NAME = 'alternate_name'
    CATALYTIC_ACTIVITY = "catalytic_activity"
    COMMENTS = "comments"
    #PROSITE_CROSS_REFERENCE = "pr"
    #SWISSPROT_CROSS_REFERENCE = "dr"

    RXFNP_EMBEDDING = "rxnfp_embedding"


    @classmethod
    def _missing_(cls, value: str):
        value = value.lower()
        for member in cls.__members__.values():
            if member.value.lower() == value:
                return member
        return None


class ECEdgeType(Enum, metaclass=ECEnumMeta):
    EC_HIERARCHY = auto()
    PROTEIN_TO_EC = auto()


class ECModel(BaseModel):
    ec_node_fields: Union[list[ECNodeField], None] = None
    edge_types: Union[list[ECEdgeType], None] = None
    test_mode: bool = False
    export_csv: bool = False
    output_dir: DirectoryPath | None = None
    add_prefix: bool = True
    organism: int | Literal["*"] | None = None
    cache_dir: Path | None = None


class EC:
    def __init__(
        self,
        ec_node_fields: Union[list[ECNodeField], None] = None,
        edge_types: Union[list[ECEdgeType], None] = None,
        test_mode: bool = False,
        export_csv: bool = False,
        output_dir: DirectoryPath | None = None,
        add_prefix: bool = True,
        organism: int | Literal["*"] | None = None,
        cache_dir: Path | None = None,
    ):

        model = ECModel(
            ec_node_fields=ec_node_fields,
            edge_types=edge_types,
            test_mode=test_mode,
            export_csv=export_csv,
            output_dir=output_dir,
            add_prefix=add_prefix,
            organism=organism,
            cache_dir=cache_dir,
        ).model_dump()

        self.export_csv = model["export_csv"]
        self.output_dir = model["output_dir"]
        self.add_prefix = model["add_prefix"]
        self.cache_dir: Path | None = Path(model["cache_dir"]) if model["cache_dir"] else None

        # no need becuase we are not creating protein to ec edges here
        # if model["organism"] in ("*", None):
        #     self.swissprots = set(uniprot._all_uniprots("*", True))
        # else:
        #     self.swissprots = set(uniprot._all_uniprots(model["organism"], True))

        # set node fields
        self.set_node_fields(ec_node_fields=model["ec_node_fields"])

        # set edge types
        self.set_edge_types(edge_types=model["edge_types"])

        # set early_stopping, if test_mode true
        self.early_stopping = None
        if model["test_mode"]:
            self.early_stopping = 100

    def _ec_cache_path(self) -> Path | None:
        """Return the path to the project-level EC JSON cache, or None if not configured."""
        if self.cache_dir is None:
            return None
        return self.cache_dir / "ec_data.json"

    def _load_ec_cache(self) -> bool:
        """
        Try to load ec_dict and enzymes from the project JSON cache.
        Returns True if successfully loaded, False otherwise.
        """
        cache_path = self._ec_cache_path()
        if cache_path is None or not cache_path.exists():
            return False
        logger.info(f"Loading EC data from cache: {cache_path}")
        with open(cache_path, encoding="utf-8") as fh:
            data = json.load(fh)
        self.ec_dict = data["ec_dict"]
        self.enzymes = data["enzymes"]
        logger.info(f"Loaded {len(self.enzymes)} EC entries from cache")
        return True

    def _save_ec_cache(self) -> None:
        """Save ec_dict and enzymes to the project JSON cache."""
        cache_path = self._ec_cache_path()
        if cache_path is None:
            return
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with open(cache_path, "w", encoding="utf-8") as fh:
            json.dump({"ec_dict": self.ec_dict, "enzymes": self.enzymes}, fh, sort_keys=True)
        logger.info(f"Saved EC data to cache: {cache_path}")

    @validate_call
    def download_ec_data(
        self,
        cache: bool = False,
        debug: bool = False,
        retries: int = 3,
        rxnfp_embedding_path: FilePath | None = None
    ) -> None:
        """
        Wrapper function to download ec data from various databases using pypath.
        Args
            cache: if True, it uses the cached version of the data, otherwise
            forces download.
            debug: if True, turns on debug mode in pypath.
            retries: number of retries in case of download error.
        """

        # Try project-level JSON cache first (faster than pypath curl cache)
        if cache and self._load_ec_cache():
            return

        from pypath.share import curl, settings
        from pypath.inputs import expasy

        with ExitStack() as stack:
            #stack.enter_context(settings.context(retries=retries))

            if debug:
                stack.enter_context(curl.debug_on())

            if not cache:
                stack.enter_context(curl.cache_off())

            logger.debug("Started downloading Expasy EC number data")
            t0 = time()

            self.enzymes = expasy.expasy_enzymes()
            dat = curl.Curl(ENZYME_DAT_URL, silent=True, large=False, encoding="utf-8")
            descriptions = enzyme_dat_descriptions(dat.result or "")
            repaired = repair_truncated_descriptions(self.enzymes, {}, descriptions)
            if repaired:
                logger.info(f"Joined multi-line DE descriptions for {len(repaired)} EC entries")

            self.enzyme_classes = expasy.expasy_enzyme_classes()

            self.prepare_ec_hierarchy_dict()
            # TODO: add rxnfp embeddings
            if False and ECNodeField.RXFNP_EMBEDDING.value in self.ec_node_fields:
                self.retrieve_rxfnp_embeddings(rxnfp_embedding_path)

            t1 = time()
            logger.info(
                f"Expasy EC number data is downloaded in {round((t1-t0) / 60, 2)} mins"
            )

        # Save to project cache for future runs
        self._save_ec_cache()
    
    def retrieve_rxfnp_embeddings(self, 
                                  rxnfp_embedding_path: FilePath | None = None):
        
        logger.info("Retrieving RXNFP ec number embeddings")

        self.ec_number_to_rxnfp_embedding = {}
        with h5py.File(rxnfp_embedding_path, "r") as f:
            for ec_number, embedding in tqdm(f.items(), total=len(f.keys())):
                self.ec_number_to_rxnfp_embedding[ec_number] = np.array(embedding).astype(np.float16)

    @validate_call
    def get_nodes(self, label: str = "ec_number") -> list[tuple]:
        if not hasattr(self, "ec_dict") or not hasattr(self, "enzymes"):
            self.download_ec_data()
        if not hasattr(self, "ec_dict"):
            self.prepare_ec_hierarchy_dict()

        logger.info("Started writing ec number nodes")

        node_list = []

        field_name_to_dict_key = {
            ECNodeField.NAME.value: "de",
            ECNodeField.ALTERNATE_NAME.value: "an",
            ECNodeField.CATALYTIC_ACTIVITY.value: "ca",
            ECNodeField.COMMENTS.value: "cc",
        }

        for index, (level_1_entry, level_1_dict) in tqdm(
            enumerate(self.ec_dict.items())
        ):
            level_1_id = self.add_prefix_to_id(
                prefix="eccode", identifier=level_1_entry
            )
            props = {}
            if ECNodeField.NAME.value in self.ec_node_fields:
                props[ECNodeField.NAME.value] = level_1_dict["name"]

            props["level"] = 0
            node_list.append((level_1_id, label, props))

            for level_2_entry, level_2_dict in level_1_dict.items():
                if level_2_entry != "name":
                    level_2_id = self.add_prefix_to_id(
                        prefix="eccode", identifier=level_2_entry
                    )
                    props = {}
                    if ECNodeField.NAME.value in self.ec_node_fields:
                        props[ECNodeField.NAME.value] = level_2_dict["name"]

                    props["level"] = 1
                    node_list.append((level_2_id, label, props))

                    for level_3_entry, level_3_dict in level_2_dict.items():
                        if level_3_entry != "name":
                            level_3_id = self.add_prefix_to_id(
                                prefix="eccode", identifier=level_3_entry
                            )
                            props = {}
                            if ECNodeField.NAME.value in self.ec_node_fields:
                                props[ECNodeField.NAME.value] = level_3_dict["name"]
                            props["level"] = 2
                            node_list.append((level_3_id, label, props))

                            if level_3_dict["entries"]:
                                for level_4_entry in level_3_dict["entries"]:
                                    level_4_id = self.add_prefix_to_id(
                                        prefix="eccode",
                                        identifier=level_4_entry,
                                    )
                                    props = {
                                        field_name : self.clean_text(self.enzymes[level_4_entry][dict_key])
                                        for field_name, dict_key in field_name_to_dict_key.items()
                                        if (field_name in self.ec_node_fields) and (dict_key in self.enzymes[level_4_entry])
                                    }

                                    props["level"] = 3
                                    # TODO: add rxnfp embeddings
                                    if False and ECNodeField.RXFNP_EMBEDDING.value in self.ec_node_fields and self.ec_number_to_rxnfp_embedding.get(level_4_entry) is not None:
                                        props[ECNodeField.RXFNP_EMBEDDING.value] = [str(emb) for emb in self.ec_number_to_rxnfp_embedding[level_4_entry]]


                                    node_list.append((level_4_id, label, props))

            if self.early_stopping and index + 1 == self.early_stopping:
                break

        # write ec node data to csv
        if self.export_csv:
            if self.output_dir:
                full_path = os.path.join(self.output_dir, "Ec.csv")
            else:
                full_path = os.path.join(os.getcwd(), "Ec.csv")

            df_list = [
                {"ec_number": _id} | props for _id, _, props in node_list
            ]
            df = pd.DataFrame.from_records(df_list)
            df.to_csv(full_path, index=False)
            logger.info(f"EC node data is written: {full_path}")

        return node_list

    def get_edges(self) -> list[tuple]:

        edge_list = []

        # if ECEdgeType.PROTEIN_TO_EC in self.edge_types:
        #     edge_list.extend(self.get_protein_ec_edges())

        if ECEdgeType.EC_HIERARCHY in self.edge_types:
            edge_list.extend(self.get_ec_hierarchy_edges())

        return edge_list

    @validate_call
    def get_ec_hierarchy_edges(
        self, label: str = "ec_number_is_a_ec_number"
    ) -> list[tuple]:
        if not hasattr(self, "ec_dict") or not hasattr(self, "enzymes"):
            self.download_ec_data()
        if not hasattr(self, "ec_dict"):
            self.prepare_ec_hierarchy_dict()

        logger.info("Started writing ec number hierarchical edges")

        edge_list = []
        for index, (level_1_entry, level_1_dict) in tqdm(
            enumerate(self.ec_dict.items())
        ):
            level_1_id = self.add_prefix_to_id(
                prefix="eccode", identifier=level_1_entry
            )

            for level_2_entry, level_2_dict in level_1_dict.items():
                if level_2_entry != "name":
                    level_2_id = self.add_prefix_to_id(
                        prefix="eccode", identifier=level_2_entry
                    )

                    edge_list.append((None, level_2_id, level_1_id, label, {}))

                    for level_3_entry, level_3_dict in level_2_dict.items():
                        if level_3_entry != "name":
                            level_3_id = self.add_prefix_to_id(
                                prefix="eccode", identifier=level_3_entry
                            )

                            edge_list.append(
                                (None, level_3_id, level_2_id, label, {})
                            )

                            if level_3_dict["entries"]:
                                for level_4_entry in level_3_dict["entries"]:
                                    level_4_id = self.add_prefix_to_id(
                                        prefix="eccode",
                                        identifier=level_4_entry,
                                    )

                                    edge_list.append(
                                        (
                                            None,
                                            level_4_id,
                                            level_3_id,
                                            label,
                                            {},
                                        )
                                    )

            if self.early_stopping and index + 1 == self.early_stopping:
                break

        # write ec hierarchy data to csv
        if self.export_csv:
            if self.output_dir:
                full_path = os.path.join(self.output_dir, "Ec_hierarchy.csv")
            else:
                full_path = os.path.join(os.getcwd(), "Ec_hierarchy.csv")

            df_list = [
                {"child_id": child, "parent_id": parent, "label": label}
                for _, child, parent, label, _ in edge_list
            ]
            df = pd.DataFrame.from_records(df_list)
            df.to_csv(full_path, index=False)
            logger.info(f"EC hierarchy edge data is written: {full_path}")

        return edge_list

    # this is moved to the uniprot adapter
    # @validate_call
    # def get_protein_ec_edges(
    #     self, label: str = "protein_catalyzes_ec_number"
    # ) -> list[tuple]:
    #     if not hasattr(self, "enzymes"):
    #         self.download_ec_data()

    #     logger.info("Started writing protein-ec number edges")

    #     edge_list = []
    #     for index, (ec_number, ec_number_items) in tqdm(
    #         enumerate(self.enzymes.items())
    #     ):
    #         if ec_number_items.get("uniprots"):
    #             for protein in ec_number_items["uniprots"]:
    #                 if protein in self.swissprots:
    #                     protein_id = self.add_prefix_to_id(
    #                         prefix="uniprot", identifier=protein
    #                     )
    #                     ec_id = self.add_prefix_to_id(
    #                         prefix="eccode", identifier=ec_number
    #                     )
    #                     edge_list.append((None, protein_id, ec_id, label, {}))

    #         if self.early_stopping and index + 1 == self.early_stopping:
    #             break

    #     # write protein-ec data to csv
    #     if self.export_csv:
    #         if self.output_dir:
    #             full_path = os.path.join(self.output_dir, "Protein_to_ec.csv")
    #         else:
    #             full_path = os.path.join(os.getcwd(), "Protein_to_ec.csv")

    #         df_list = [
    #             {"protein_id": protein_id, "ec_id": ec_id}
    #             for _, protein_id, ec_id, _, _ in edge_list
    #         ]
    #         df = pd.DataFrame.from_records(df_list)
    #         df.to_csv(full_path, index=False)
    #         logger.info(f"Protein-ec edge data is written: {full_path}")

    #     return edge_list

    def _add_ec_hierarchy_level(self, ec_level1 : str, ec_level2 : str, ec_level3 : str) -> str:
        """
        prepare dicts in enzyme_classes to represent hierarchy
        """
        level_1_entry = f'{ec_level1}.-.-.-'
        level_2_entry = f'{ec_level1}.{ec_level2}.-.-'
        if (ec_level1 is not None) and (level_1_entry not in self.ec_dict):
            self.ec_dict[level_1_entry] = dict()
            if (ec_level2 is not None) and (level_2_entry not in self.ec_dict[level_1_entry]):
                self.ec_dict[level_1_entry][level_2_entry] = dict()
        
    
    def prepare_ec_hierarchy_dict(self) -> None:

        if not hasattr(self, "enzyme_classes"):
            self.enzyme_classes = expasy.expasy_enzyme_classes()

        if not hasattr(self, "enzymes"):
            self.enzymes = expasy.expasy_enzymes()

        logger.debug("Started preparing ec hierarchy dictionary")

        self.ec_dict = {}
#        print("enzyme_classes", self.enzyme_classes)
#         print("enzymes", self.enzymes)

        for ec_level1, ec_level2, ec_level3, name in self.enzyme_classes:
            name = self.clean_text(name)
            #print("ec_level1", ec_level1, "ec_level2", ec_level2, "ec_level3", ec_level3, "name", name)
            entry = f"{ec_level1}.{ec_level2}.{ec_level3}.-"
            entry = entry.replace(" ", "")
            entry = entry.replace("None", "-")
            #print("entry", entry)

            self._add_ec_hierarchy_level(ec_level1, ec_level2, ec_level3)
            if ec_level1 is None:
                logger.warning(f"Skipping invalid EC entry: {name}")
                continue
            # if there is 3 - in the entry, it is a level 1 entry
            elif ec_level2 is None:
                self.ec_dict[entry] = {"name": name}
            # if there is 2 - in the entry, it is a level 2 entry
            elif ec_level3 is None:
                level_1_entry = f'{ec_level1}.-.-.-'
                self.ec_dict[level_1_entry][entry] = {"name": name}
            # if there is 1 - in the entry, it is a level 3 entry
            else:
                level_1_entry = f'{ec_level1}.-.-.-'
                level_2_entry = f'{ec_level1}.{ec_level2}.-.-'
                self.ec_dict[level_1_entry][level_2_entry][entry] = {
                    "name": name,
                    "entries": [], 
                }

        for level_4 in self.enzymes.keys():
            if not self.enzymes[level_4]["de"].startswith(
                "Transferred entry"
            ) and not self.enzymes[level_4]["de"].startswith("Deleted"):
                ec_level1, ec_level2, ec_level3, ec_level4 = level_4.split(".")
                level_1_entry = f'{ec_level1}.-.-.-'
                level_2_entry = f'{ec_level1}.{ec_level2}.-.-'
                level_3_entry = f'{ec_level1}.{ec_level2}.{ec_level3}.-'
                self.ec_dict[level_1_entry][level_2_entry][level_3_entry][
                    "entries"
                ].append(level_4)

    @validate_call
    def add_prefix_to_id(
        self, prefix: str = None, identifier: str = None, sep: str = ":"
    ) -> str:
        """
        Adds prefix to database id
        """
        if self.add_prefix and identifier:
            return normalize_curie(prefix + sep + identifier)

        return identifier

    def set_node_fields(self, ec_node_fields):
        if ec_node_fields:
            self.ec_node_fields = [field.value for field in ec_node_fields]
        else:
            self.ec_node_fields = [field.value for field in ECNodeField]

    def set_edge_types(self, edge_types):
        self.edge_types = edge_types or list(ECEdgeType)

    def clean_text(
        self, text: str = None,
    ) -> str:
        """
        remove biocypher special characters from text fields
        """
        special_chars_map = {
            "|": ",", # pipe used to separate multiple values in biocypher
            "'": "\u2019", # single quote used to quote strings in biocypher
        }
        if isinstance(text, str):
            for char, replacement in special_chars_map.items():
                text = text.replace(char, replacement)
            return text
        elif isinstance(text, list):
            return [self.clean_text(t) for t in text]
        else:
            return text
        