# Ray* (ICRA 2024), ROS 2 Humble: planner, RViz panel, upstream tests, and a
# headless demo that checks the planner against an independent enumeration.
#
# Build (image of about 2.7 GB):
#     docker build -t raystar:demo .
#
# Run the whole demo (no display; about 2 minutes, ends by itself with "[demo] RESULT: ..."):
#     docker run --rm --cpus=2 raystar:demo
#
# Keep the tables, CSV files and logs (the folder must be writable by uid 1000):
#     docker run --rm --cpus=2 -e OUT_DIR=/out -v "$PWD/out:/out" raystar:demo
#
# Upstream test suite:
#     docker run --rm --cpus=2 raystar:demo bash docker/run_tests.sh
FROM ros:humble-ros-base

ENV DEBIAN_FRONTEND=noninteractive
SHELL ["/bin/bash", "-eo", "pipefail", "-c"]

RUN printf 'Acquire::Retries "10";\nAcquire::http::Timeout "60";\n' > /etc/apt/apt.conf.d/80-retries \
    && apt-get update && apt-get install -y --no-install-recommends \
        libcgal-dev libgmp-dev libmpfr-dev libboost-dev qtbase5-dev \
        curl python3-numpy python3-pil \
    && rm -rf /var/lib/apt/lists/*

RUN apt-get update && apt-get install -y --no-install-recommends \
        ros-humble-rviz-common ros-humble-nav2-map-server ros-humble-nav2-lifecycle-manager \
        ros-humble-ament-cmake-gtest ros-humble-ament-cmake-flake8 \
        ros-humble-ament-cmake-cppcheck ros-humble-ament-cmake-pytest \
        ros-humble-ament-cmake-lint-cmake ros-humble-ament-lint-auto \
    && rm -rf /var/lib/apt/lists/*

RUN useradd --create-home --uid 1000 demo && mkdir -p /ws/src/raystar && chown -R demo:demo /ws
USER demo
WORKDIR /ws

# The authors' 600 x 600 map and their figures, from the sources of their
# preprint arXiv:2207.13604 (not copied into this repository).
COPY --chown=demo:demo docker/fetch_map.sh /ws/fetch_map.sh
RUN bash /ws/fetch_map.sh /ws/arxiv

COPY --chown=demo:demo raystar /ws/src/raystar/raystar
COPY --chown=demo:demo raystar_interfaces /ws/src/raystar/raystar_interfaces
COPY --chown=demo:demo raystar_rviz_plugins /ws/src/raystar/raystar_rviz_plugins

ARG BUILD_JOBS=2
RUN source /opt/ros/humble/setup.bash \
    && MAKEFLAGS="-j${BUILD_JOBS}" colcon build --merge-install --parallel-workers 1 \
        --event-handlers console_direct+ \
        --cmake-args -DCMAKE_BUILD_TYPE=RelWithDebInfo -DBUILD_TESTING=ON -DRAYSTAR_BUILD_PROFILING=ON

COPY --chown=demo:demo docker /ws/docker
RUN cmake -S docker/bench -B build/bench -DCMAKE_BUILD_TYPE=Release \
        -DRAYSTAR_SRC=/ws/src/raystar/raystar -DRAYSTAR_CORE_DIR=/ws/build/raystar \
    && cmake --build build/bench -j "${BUILD_JOBS}"

CMD ["bash", "docker/run_demo.sh"]
