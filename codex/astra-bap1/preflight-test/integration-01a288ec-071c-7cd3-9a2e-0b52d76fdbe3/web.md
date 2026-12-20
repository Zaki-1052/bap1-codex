# Installing from a local directory

Can pip install a wheel from a local directory without scanning package indexes?

Yes. I ran a live native web search for pip install, --no-index and local archives, then opened the [official pip install documentation](https://pip.pypa.io/en/stable/cli/pip_install/). The “Argument Handling” list includes local wheels. The examples give this command for a local directory without scanning indexes.

```sh
python -m pip install --no-index --find-links=relative/dir/ SomePackage
```

I used the same options in [offline.sh](offline.sh). The [installation log](offline.log) records pip 25.0.1 processing the local wheel. The documentation lookup used the native web service. The separate shell download attempt is in [package.log](package.log).
