from time import perf_counter

from rich import print


class Timer:
    """Prints how long the code inside it took.

        with Timer():
            initialize()
            fly()"""

    def __enter__(self):
        self.start = perf_counter()
        return self


    def __exit__(self, error, *_):
        seconds = perf_counter() - self.start
        elapsed = f"{seconds:.2f} s" if seconds < 60 else "{} min {} s".format(*divmod(round(seconds), 60))

        if error:
            print(f"\n[bold red]✗[/] Stopped after [bold]{elapsed}[/]\n")
        else:
            print(f"\n[bold green]✓[/] Finished in [bold]{elapsed}[/]\n")
