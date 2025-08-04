/**
 * @file solution.cc
 * @brief Implements the Starlink Beam Planner algorithm for assigning satellite beams to users under geometric and frequency constraints.
 *
 * Each satellite can form up to 32 beams, each using one of four colors (A, B, C, D).
 * Constraints:
 *  - From the user's perspective: beam must be within 45° of vertical.
 *  - From the satellite's perspective: beams of the same color must be at least 10° apart.
 *
 * The program reads input from a file specifying users, satellites, and interferers,
 * then outputs beam assignments as "user sat color" lines to stdout.
 */

#include <iostream>
#include <fstream>
#include <string>
#include <map>
#include <set>
#include <vector>
#include <sstream>
#include <cmath>
#include <utility>

#define PI 3.14159265   /**< Mathematical constant π for degree-radian conversions */
#define COLORINDEX 2    /**< Index in configuration vector where color is stored */
#define OVERFLOWSATS 33 /**< Max beams per satellite + 1 sentinel value */

/**
 * @brief Comparator struct for sorting pairs by their second element (value).
 */
struct {
    bool operator()(const std::pair<int, int>& left,
                    const std::pair<int, int>& right) {
        return left.second < right.second;
    }
} sorter;

/**
 * @brief Constructs a vector from base->tip points in 3D space.
 *
 * @param tip  The endpoint coordinates [x, y, z].
 * @param base The startpoint coordinates [x, y, z].
 * @return A vector [x3, y3, z3] representing tip - base.
 */
std::vector<double> ConstructVector(const std::vector<double>& tip,
                                    const std::vector<double>& base) {
    std::vector<double> newArrow(3);
    newArrow[0] = tip[0] - base[0];
    newArrow[1] = tip[1] - base[1];
    newArrow[2] = tip[2] - base[2];
    return newArrow;
}

/**
 * @brief Checks if the angle between two vectors is less than a given range.
 *
 * Computes the angle via the dot product formula and compares to `range` degrees.
 *
 * @param a     First vector [x, y, z].
 * @param b     Second vector [x, y, z].
 * @param range Maximum allowed angle in degrees.
 * @return true if angle(a, b) < range; false otherwise.
 */
bool WithinAngleRange(const std::vector<double>& a,
                      const std::vector<double>& b,
                      double range) {
    double dotproduct = a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
    double aLen = std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
    double bLen = std::sqrt(b[0]*b[0] + b[1]*b[1] + b[2]*b[2]);
    double cosTheta = dotproduct / (aLen * bLen);
    double degrees = std::acos(cosTheta) * 180.0 / PI;
    return (degrees < range);
}

/**
 * @brief Builds a map of users to satellites whose beams are within 45° vertical constraint.
 *
 * For each user, calculates user->sat vector and tests angle against user location vector.
 *
 * @param users      Map of userID to [x, y, z] coordinates on Earth's surface.
 * @param sats       Map of satID to [x, y, z] coordinates in orbit.
 * @param inRangeSats Output map: userID -> list of reachable satellite IDs.
 */
void BuildInRangeSatellitesDictionary(
    const std::map<int, std::vector<double>>& users,
    const std::map<int, std::vector<double>>& sats,
    std::map<int, std::vector<int>>& inRangeSats) {
    for (const auto& [userID, userCoords] : users) {
        std::vector<int> satelliteIDs;
        for (const auto& [satID, satCoords] : sats) {
            auto vecUS = ConstructVector(satCoords, userCoords);
            // Check user vertical angle constraint (45°)
            if (WithinAngleRange(vecUS, userCoords, 45.0)) {
                satelliteIDs.push_back(satID);
            }
        }
        inRangeSats[userID] = satelliteIDs;
    }
}

/**
 * @brief Filters in-range satellites by ignoring those occluded by interferers.
 *
 * For each user-satellite pair in range, ensures the satellite beam
 * is not within 20° of any interferer vector from user.
 *
 * @param users               User coordinates map.
 * @param sats                Satellite coordinates map.
 * @param interferers         Interferer coordinates map.
 * @param inRangeUserSatsMap  Input map: user -> satellites in range.
 * @param validUserSatsMap    Output map: user -> satellites passing interference test.
 */
void BuildValidSatellitesDictionary(
    const std::map<int, std::vector<double>>& users,
    const std::map<int, std::vector<double>>& sats,
    const std::map<int, std::vector<double>>& interferers,
    const std::map<int, std::vector<int>>& inRangeUserSatsMap,
    std::map<int, std::vector<int>>& validUserSatsMap) {
    for (const auto& [userID, satList] : inRangeUserSatsMap) {
        const auto& userCoords = users.at(userID);
        std::vector<int> validSats;
        for (int satID : satList) {
            auto beamVec = ConstructVector(sats.at(satID), userCoords);
            bool valid = true;
            for (const auto& [intfID, intfCoords] : interferers) {
                auto intfVec = ConstructVector(intfCoords, userCoords);
                // Check interference within 20°
                if (WithinAngleRange(beamVec, intfVec, 20.0)) {
                    valid = false;
                    break;
                }
            }
            if (valid) validSats.push_back(satID);
        }
        validUserSatsMap[userID] = validSats;
    }
}

/**
 * @brief Inverts user->satellite map to satellite->users map.
 *
 * @param validUserSatsMap         Input map: user -> valid satellites.
 * @param validUsersForSatellites  Output map: satellite -> users that can connect.
 */
void CreateSatellitesToUsers(
    const std::map<int, std::vector<int>>& validUserSatsMap,
    std::map<int, std::vector<int>>& validUsersForSatellites) {
    for (const auto& [userID, satList] : validUserSatsMap) {
        for (int satID : satList) {
            validUsersForSatellites[satID].push_back(userID);
        }
    }
}

/**
 * @brief Builds conflict lists for users competing for the same satellite beams of same color.
 *
 * Two users conflict if the angle between their sat->user vectors is < 10°.
 *
 * @param users             Map of user coordinates.
 * @param sats              Map of satellite coordinates.
 * @param freshUserIDs      List of unassigned users for this satellite.
 * @param userColorConflicts Output map: userID -> list of conflicting userIDs.
 * @param satID             The satellite ID under consideration.
 */
void CreateColorConflicts(
    const std::map<int, std::vector<double>>& users,
    const std::map<int, std::vector<double>>& sats,
    const std::vector<int>& freshUserIDs,
    std::map<int, std::vector<int>>& userColorConflicts,
    int satID) {
    for (int u1 : freshUserIDs) {
        std::vector<int> conflicts;
        for (int u2 : freshUserIDs) {
            if (u1 == u2) continue;
            auto vec1 = ConstructVector(users.at(u1), sats.at(satID));
            auto vec2 = ConstructVector(users.at(u2), sats.at(satID));
            // Conflict if color beams would be within 10°
            if (WithinAngleRange(vec1, vec2, 10.0)) {
                conflicts.push_back(u2);
            }
        }
        userColorConflicts[u1] = conflicts;
    }
}

/**
 * @brief Maps integer color codes (1-4) to labels A-D.
 *
 * @param colorToConsider Integer in [1..4].
 * @return "A", "B", "C", or "D". Returns "ERROR" otherwise.
 */
std::string matchColorNumberToLabel(int colorToConsider) {
    switch(colorToConsider) {
        case 1: return "A";
        case 2: return "B";
        case 3: return "C";
        case 4: return "D";
    }
    return "ERROR";
}

/**
 * @brief Main greedy optimizer: assigns users to satellites with color selection.
 *
 * Iterates satellites sorted by potential user count, then for each unassigned user:
 *  - Computes color conflicts
 *  - Picks the first available color not used by any conflicting neighbor
 *  - Emits assignment and marks user assigned
 *
 * @param users                    Map of user coordinates.
 * @param sats                     Map of satellite coordinates.
 * @param validUsersForSatellites  Map: satellite -> eligible user list.
 * @param userMatches              Output map: userID -> [satID, beam#, colorCode].
 * @param orderedByUserSatellites  List of <satID, potentialUserCount> pairs.
 */
void OptimizeMatches(
    const std::map<int, std::vector<double>>& users,
    const std::map<int, std::vector<double>>& sats,
    const std::map<int, std::vector<int>>& validUsersForSatellites,
    std::map<int, std::vector<int>>& userMatches,
    std::vector<std::pair<int, int>>& orderedByUserSatellites) {
    for (auto& [satID, _] : orderedByUserSatellites) {
        int beamNumber = 1;
        // Gather fresh (unassigned) users for this satellite
        std::vector<int> freshUserIDs;
        for (int uid : validUsersForSatellites.at(satID)) {
            if (userMatches.find(uid) == userMatches.end())
                freshUserIDs.push_back(uid);
        }

        // Build conflict graph for this satellite
        std::map<int, std::vector<int>> userColorConflicts;
        CreateColorConflicts(users, sats, freshUserIDs, userColorConflicts, satID);

        std::set<int> allColors = {1,2,3,4};
        // Assign beams until capacity reached
        for (int uid : freshUserIDs) {
            if (beamNumber == OVERFLOWSATS) break;
            if (userMatches.count(uid)) continue;

            // Determine colors used by conflicting neighbors
            std::set<int> impossible;
            for (int neighbor : userColorConflicts[uid]) {
                if (userMatches.count(neighbor)) {
                    impossible.insert(userMatches[neighbor][COLORINDEX]);
                }
            }

            // Pick first available color
            for (int c : allColors) {
                if (!impossible.count(c)) {
                    std::vector<int> cfg = {satID, beamNumber, c};
                    std::string label = matchColorNumberToLabel(c);
                    std::cout << "sat " << satID
                              << " beam " << beamNumber
                              << " user " << uid
                              << " color " << label << "\n";
                    userMatches[uid] = cfg;
                    beamNumber++;
                    break;
                }
            }
        }
    }
}

/**
 * @brief Parses input file to populate user, satellite, and interferer coordinate maps.
 *
 * Expected line format:
 *   user|sat|interferer <id> <x> <y> <z>
 * Lines starting with '#' or empty are ignored.
 *
 * @param filename     Path to input file.
 * @param users        Output map: userID -> [x,y,z].
 * @param sats         Output map: satID -> [x,y,z].
 * @param interferers  Output map: interfererID -> [x,y,z].
 */
void PopulateDictionaries(
    char* filename,
    std::map<int, std::vector<double>>& users,
    std::map<int, std::vector<double>>& sats,
    std::map<int, std::vector<double>>& interferers) {
    std::ifstream myfile(filename);
    if (!myfile.is_open()) {
        perror("Error opening input file");
        exit(EXIT_FAILURE);
    }

    std::string line;
    while (std::getline(myfile, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        std::string token;
        int flagbit = -1;
        std::vector<std::string> tokens;

        // Tokenize and detect record type
        while (iss >> token) {
            if (token == "#") break;
            if (token == "user")      flagbit = 0;
            else if (token == "sat")  flagbit = 1;
            else if (token == "interferer") flagbit = 2;
            else tokens.push_back(token);
        }
        if (flagbit < 0) continue;
        int id = std::stoi(tokens[0]);
        std::vector<double> coords;
        for (size_t i = 1; i < tokens.size(); ++i) {
            coords.push_back(std::stod(tokens[i]));
        }
        switch (flagbit) {
            case 0: users[id] = coords; break;
            case 1: sats[id] = coords; break;
            case 2: interferers[id] = coords; break;
        }
    }
}

/**
 * @brief Fills vector with <satID, userCount> pairs for sorting.
 *
 * @param validUsersForSatellites Map: satellite -> eligible users.
 * @param orderedByUserSatellites Output vector of pairs to sort by userCount.
 */
void CreateSortedVectorForSatellites(
    const std::map<int, std::vector<int>>& validUsersForSatellites,
    std::vector<std::pair<int, int>>& orderedByUserSatellites) {
    for (const auto& [satID, users] : validUsersForSatellites) {
        orderedByUserSatellites.emplace_back(satID, users.size());
    }
    // Optionally sort: std::sort(..., sorter);
}

// Entry point is commented out to allow embedding in larger harness
// int main(int argc, char** argv) { ... }
