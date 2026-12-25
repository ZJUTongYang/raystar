#!/usr/bin/env python3
"""Send planning requests to a running Raystar node and check the answers.

usage: action_demo.py readme <map.pgm> <enumerate_paths>
       action_demo.py rvrl

Exit code: 0 all fine; 3 every path is found, but some more than once; 1 other errors.
"""
import subprocess
import sys

from geometry_msgs.msg import PoseStamped
from raystar_interfaces.action import PlanRaystarGoalSet, PlanRaystarPaths
from raystar_interfaces.msg import MapStatus
import rclpy
from rclpy.action import ActionClient
from rclpy.node import Node
from rclpy.qos import DurabilityPolicy, QoSProfile, ReliabilityPolicy


class Client(Node):
    """Wait for the cached map and call the two planning actions."""

    def __init__(self):
        super().__init__('raystar_demo_client')
        self.status = None
        qos = QoSProfile(depth=1, reliability=ReliabilityPolicy.RELIABLE,
                         durability=DurabilityPolicy.TRANSIENT_LOCAL)
        self.create_subscription(MapStatus, '/raystar/map_status', self.on_status, qos)

    def on_status(self, message):
        self.status = message

    def wait_for_map(self):
        for _ in range(600):
            rclpy.spin_once(self, timeout_sec=0.1)
            if self.status is not None:
                return
        raise RuntimeError('no map status after 60 s')

    def pose(self, x, y):
        pose = PoseStamped()
        pose.header.frame_id = self.status.header.frame_id
        pose.pose.position.x, pose.pose.position.y = float(x), float(y)
        pose.pose.orientation.w = 1.0
        return pose

    def call(self, action, name, goal):
        client = ActionClient(self, action, name)
        if not client.wait_for_server(timeout_sec=60.0):
            raise RuntimeError(f'no action server {name}')
        sent = client.send_goal_async(goal)
        rclpy.spin_until_future_complete(self, sent, timeout_sec=60.0)
        handle = sent.result()
        if handle is None or not handle.accepted:
            raise RuntimeError(f'goal rejected by {name}')
        done = handle.get_result_async()
        rclpy.spin_until_future_complete(self, done, timeout_sec=120.0)
        return done.result().result


def geometry(path):
    """Return the points of a path without those that it passes straight on."""
    points = []
    for pose in path.poses:
        x, y = pose.pose.position.x, pose.pose.position.y
        while len(points) > 1:
            (x0, y0), (x1, y1) = points[-2:]
            turn = (x1 - x0) * (y - y1) - (y1 - y0) * (x - x1)
            if abs(turn) > 1e-9 or (x1 - x0) * (x - x1) + (y1 - y0) * (y - y1) <= 0:
                break
            points.pop()
        points.append((x, y))
    return tuple((round(x, 6), round(y, 6)) for x, y in points)


def same_lengths(costs, truth):
    """Compare two sorted lists of lengths in metres."""
    return len(costs) == len(truth) and all(abs(a - b) < 1e-3 for a, b in zip(costs, truth))


def readme_request(node, pgm, enumerate_paths):
    """Run the README preset: two goals with length budgets of 7 m and 6 m."""
    goals = [((6.7, 7.7), (47, 47), 7.0), ((6.7, 3.3), (47, 3), 6.0)]
    met = works = True
    for crossing in (False, True):
        request = PlanRaystarGoalSet.Goal()
        request.map_id = node.status.map_id
        request.start = node.pose(2.3, 3.3)
        request.goals = [node.pose(*g[0]) for g in goals]
        request.max_path_lengths = [g[2] for g in goals]
        request.allow_self_crossing = crossing
        result = node.call(PlanRaystarGoalSet, '/raystar/plan_goal_set', request)
        info = result.result_info
        for (metres, cell, budget), answer in zip(goals, result.goal_results):
            costs = [p.cost for p in answer.path_results]
            different = {geometry(p.topology_path): p.cost for p in answer.path_results}
            text = subprocess.run(
                [enumerate_paths, pgm, '3', '3', str(cell[0]), str(cell[1]), str(budget * 10),
                 str(int(crossing))], check=True, capture_output=True, text=True).stdout
            truth = [float(v) / 10 for v in text.split()]
            complete = (result.success and answer.result_info.search_complete
                        and answer.result_info.output_complete)
            met = met and complete and same_lengths(costs, truth)
            works = works and complete and same_lengths(sorted(different.values()), truth)
            print(f'[A] goal {metres}, at most {budget} m, self-crossing '
                  f'{"allowed" if crossing else "excluded"}: {len(costs)} paths, '
                  f'{len(different)} different, enumeration {len(truth)}, '
                  f'search complete: {complete}')
        print(f'    {info.expanded_nodes} tree nodes, map {info.map_time_ms:.2f} ms, '
              f'planning {info.plan_time_ms:.2f} ms')
    # Only for information: the first goal, moved off the lines through obstacle corners.
    request.goals = [node.pose(6.7 + 1e-7, 7.7 + 1.4142e-7)]
    request.max_path_lengths = [7.0]
    result = node.call(PlanRaystarGoalSet, '/raystar/plan_goal_set', request)
    count = len(result.goal_results[0].path_results)
    print(f'    first goal moved by 0.2 micrometres: {count} paths')
    print(f'[A] README request, number and lengths of the paths: {"met" if met else "not met"}')
    if not works:
        return 1
    return 0 if met else 3


def rvrl_requests(node):
    """Ask for the four shortest paths to the authors' four goals."""
    good = True
    for cell in [(445, 428), (320, 463), (467, 299), (111, 206)]:
        request = PlanRaystarPaths.Goal()
        request.map_id = node.status.map_id
        request.start = node.pose(350 * 0.2, 300 * 0.2)
        request.goal = node.pose(cell[0] * 0.2, cell[1] * 0.2)
        request.search_mode = PlanRaystarPaths.Goal.SEARCH_MODE_TOP_K
        request.k = 4
        request.allow_self_crossing = True
        result = node.call(PlanRaystarPaths, '/raystar/plan_paths', request)
        info = result.result_info
        good = good and result.success and len(result.path_results) == 4
        print(f'[action] goal {cell}: ' + ', '.join(f'{p.cost:.3f}' for p in result.path_results)
              + f' m; {info.expanded_nodes} nodes, map {info.map_time_ms:.1f} ms, '
              f'planning {info.plan_time_ms:.1f} ms {"" if result.success else result.message}')
    return 0 if good else 1


def main():
    rclpy.init()
    node = Client()
    try:
        node.wait_for_map()
        if sys.argv[1] == 'readme':
            return readme_request(node, sys.argv[2], sys.argv[3])
        return rvrl_requests(node)
    finally:
        node.destroy_node()
        rclpy.shutdown()


if __name__ == '__main__':
    sys.exit(main())
