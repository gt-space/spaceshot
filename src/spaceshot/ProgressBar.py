from threading import Event, Thread

import h5py
from h5py._objects import phil
from rich.progress import BarColumn, MofNCompleteColumn, Progress, TextColumn, TimeElapsedColumn, TimeRemainingColumn


class ProgressBar:
    """Shows how far a Monte Carlo is, and about how long is left.

        with ProgressBar("Dispersion.h5", samples=100):
            study = MonteCarlo(..., samples=100, filename="Dispersion.h5")

    It counts the runs in the file of the study, which FullFlow writes about once a second."""

    def __init__(self, filename: str, samples: int, group: str = "study"):
        self.filename = filename
        self.group = group
        self.stop = Event()
        self.thread = Thread(target=self.watch, daemon=True)
        self.progress = Progress(
            TextColumn("Monte Carlo"),
            BarColumn(),
            MofNCompleteColumn(),
            TimeElapsedColumn(),
            TextColumn("left"),
            TimeRemainingColumn(),
        )
        self.task = self.progress.add_task("", total=samples)


    def __enter__(self):
        self.progress.start()
        self.thread.start()
        return self


    def __exit__(self, *_):
        self.stop.set()
        self.thread.join()
        self.update()
        self.progress.stop()


    def watch(self):
        while not self.stop.wait(0.5):
            self.update()


    def update(self):
        try:
            # The lock of h5py itself, so that the study never finds the file open when it wants to write
            with phil, h5py.File(self.filename, "r") as file:
                status = file[self.group]["status"]
                finished = status["success"][()] | (status["message"][()] != b"")
        except (OSError, KeyError):     # not there yet, or being written
            return
        self.progress.update(self.task, completed=int(finished.sum()))
