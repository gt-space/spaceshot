from time import perf_counter


class Timer:
    """Prints how long the code inside it took.

        with Timer():
            initialize()
            fly()"""

    def __enter__(self):
        self.start = perf_counter()
        return self


    def __exit__(self, *_):
        print(f"Elapsed time: {perf_counter() - self.start:.2f} seconds")
