# pyDCA: Docker Workaround

Create a Dockerfile with the following content:
```bash
FROM python:3.12-slim

# Install build dependencies
RUN apt-get update && apt-get install -y \
    g++ \
    libomp-dev \
    && rm -rf /var/lib/apt/lists/*

RUN pip install pydca
WORKDIR /data
```

Build your docker image in the terminal:
```bash
$ docker build -t pydca:latest .
```


Run a new container interactively in your terminal:
```bash
$ mkdir -p data
$ docker run -it --volume $(pwd)/data:/data pydca:latest bash
```

