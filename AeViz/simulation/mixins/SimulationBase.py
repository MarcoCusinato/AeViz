import os

import h5py
import numpy as np

from AeViz.cell.cell import cell
from AeViz.cell.ghost import ghost
from AeViz.grid.grid import grid
from AeViz.units import u
from AeViz.units.aerray import aerray
from AeViz.units.aeseries import aeseries
from AeViz.utils.decorators.grid import get_grid
from AeViz.utils.decorators.simulation import hdf_isopen, subtract_tob
from AeViz.utils.files.file_utils import load_file
from AeViz.utils.files.parfiles import (
    get_indices_from_parfile,
    get_initial_parameters,
    get_simulation_info,
    get_stencils,
    load_parfile,
)
from AeViz.utils.files.path_utils import (
    find_simulation,
    local_storage_folder,
    pltf,
    simulation_local_storage_folder,
)
from AeViz.utils.physics.time import time_array


class SimulationCore:
    def __init__(self, simulation_name, simulation_folder_path=None, dim=None):
        """
        Simulation class initialization. This is the class that should
        be called when loading up a simulation.
        Methods are loaded at runtime based on the simulation type.
        """
        # Let's set up the main parameters that define a simulation,
        # dimension, geometry, path and name
        # Also let's load the indices of the specific quantities
        self.simulation_name = simulation_name
        self.path = find_simulation(
            self.simulation_name, pltf(), simulation_folder_path, dim
        )
        parfile = load_parfile("start.pars", os.path.join(self.path, "pars"))
        (
            self.GEOM,
            self.dim,
            self.relativistic,
            self.evolved_qts,
            self.lapse_form,
        ) = get_simulation_info(parfile)
        self.ghost_cells = get_stencils(parfile)
        self.hydroTHD_index = get_indices_from_parfile(parfile)
        self.cell = cell(
            self.path, self.dim, geom=self.GEOM, neu=self.evolved_qts["neudim"]
        )
        self.ghost = ghost(self.ghost_cells)
        self.storage_path = simulation_local_storage_folder(
            pltf(), self.simulation_name, self.dim, self.path
        )
        self.utils_path = os.path.join(local_storage_folder(pltf()), ".utils")
        del parfile
        if self.GEOM == 2:
            # if in spherical symmetry we suppose we are simulating a
            # SN, so try to load the information about the progenitor
            self.grid = grid.from_cell(self.cell, self.ghost)
            try:
                self.initial_parameters = get_initial_parameters(
                    os.path.join(self.path, "pars")
                )
            except:
                self.initial_parameters = None

        ## Private attributes
        ## Paths to the main simulation folders
        self.__log_path = os.path.join(self.path, "log")
        self.__hdf_path = os.path.join(self.path, "outp-hdf")
        ## Dictionary containing the opened log files. Useful especially
        ## when working remote
        self.__loaded_files = {}
        ## Opened file name
        self.__data_h5 = None
        self.__opened_hdf_file = ""
        self.__hdf_file_list = self.__get_hdf_file_list()
        self.tob = None
        self.no_new = True  ## We do not compute the new postprocessing

    ## -----------------------------------------------------------------
    ## UTILITIES
    ## -----------------------------------------------------------------

    ## FILE LIST AND FILE SEARCH
    def __get_hdf_file_list(self):
        """
        List of all the 'timestep' files in the outp-hdf folder.
        """
        file_list = os.listdir(self.__hdf_path)
        # remove x00 files
        file_list = [x for x in file_list if x.startswith("h")]
        # return the sorted list of files
        file_list.sort()
        return file_list

    @property
    def data_h5(self):
        return self.__data_h5

    @property
    def hdf_file_list(self):
        return self.__hdf_file_list

    @property
    def log_path(self):
        return self.__log_path

    def open_timestep(self, file_name: str) -> None:
        """
        Opens the corresponding binary file if exists. If it is already
        open it does nothing.

        Parameters
        ----------
        file_name : str
            name of the file to open

        Raises
        ------
        ValueError
            File not exists.
        """
        if file_name not in self.hdf_file_list:
            raise ValueError(f"File {file_name} does not exist.")
        if self.__opened_hdf_file == file_name and self.__data_h5 is not None:
            return
        if self.__data_h5 is not None:
            self.__data_h5.close()

        self.__opened_hdf_file = file_name
        self.__data_h5 = h5py.File(
            os.path.join(self.__hdf_path, file_name), "r"
        )

    def load_log_file(self, file_name: str) -> np.array:
        """
        Loads a text file into a numpy array and stores it.

        Parameters
        ----------
        file_name : str
            name of the file to load

        Returns
        -------
        np.array
            2D table containing the selected log file

        Raises
        ------
        ValueError
            When the selected file does not exist
        """
        if file_name not in os.listdir(self.__log_path):
            raise ValueError(
                f"File named {file_name} is not among the log files."
            )
        if not file_name in self.__loaded_files:
            self.__loaded_files[file_name] = load_file(
                self.__log_path, file_name
            )
        return self.__loaded_files[file_name]

    def find_file_from_time(
        self, time_to_find, return_index=False, tob_corrected=True
    ):
        """
        Returns the name of the file corresponding to the given time. If
        return_index is True, returns the index of the file in the
        hdf_file_list. If time_in_ms is True, the time to giveis in ms,
        otherwise is in s.
        """
        if not isinstance(time_to_find, aerray):
            time_to_find = aerray(time_to_find, u.s)
        time_to_find = time_to_find.to(u.s)

        file_list = self.hdf_file_list
        time = time_array(self)
        if not tob_corrected and self.GEOM == 2:
            time += self.tob
        index = np.argmax(time >= time_to_find)
        if return_index:
            return file_list[index], index
        return file_list[index]

    ## ERROR
    @get_grid
    @hdf_isopen
    def error(self, file_name, **kwargs):
        data = self.ghost.remove_ghost_cells(
            np.squeeze(
                self.data_h5["thd/data"][
                    ..., self.hydroTHD_index["thd"]["I_EOSERR"]
                ]
            ),
            self.dim,
        )
        return aerray(
            data,
            u.dimensionless_unscaled,
            "error",
            r"$\mathrm{Error}$",
            cmap="seismic",
            limits=[0, 1],
            log=False,
        )

    @subtract_tob
    def global_error(self, tob_corrected=True, **kwargs):
        data = self.load_log_file["erg.dat"]
        return aeseries(
            aerray(
                data[:, -1],
                u.dimensionless_unscaled,
                "error",
                r"$\mathrm{Error cells}$",
                cmap="seismic",
                limits=[1, 1e3],
                log=True,
            ),
            time=aerray(
                data[:, 2], u.s, "time", r"$t$", None, [0, data[-1, 2]], False
            ),
        )

    ## QOF
    def neglect_new(self):
        self.no_new = not self.no_new

    ## TIME
    @hdf_isopen
    def time(self, file_name, tob_corrected=True):
        """
        Time of the simulation. If tob_corrected is True, the time is
        corrected for the time of bounce.
        """
        data = aerray(self.data_h5["Parameters/t"][0], u.s, "time", "$t$")
        if tob_corrected:
            data -= self.tob
            data.set("time", r"$t-t_\mathrm{b}$")
        return data

    def time_of_bounce(self):
        raise NotImplementedError(
            "Not implemented in this class, refer to 'SupernovaMethods'"
        )
