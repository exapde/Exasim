/*
    readpdeapp.cpp

    This file provides functionality for parsing PDE application input files, extracting parameters, and initializing PDE data structures for use in numerical simulations.

    Main Components:
    ----------------

    1. InputParams Struct:
        - Holds all parsed input parameters from the PDE application file.
        - Includes maps for string, double, and integer parameters.
        - Contains vectors for boundary conditions, physics parameters, and other simulation-specific data.

    2. Helper Functions:
        - parseList<T>: Parses a list of numbers from a string buffer enclosed in square brackets.
        - parseStringList: Parses a list of strings from a buffer, extracting quoted strings.
        - trim: Removes leading and trailing whitespace from a string.
        - tokenizeBraceList: Tokenizes comma- or whitespace-separated numeric lists, respecting parentheses nesting.
        - parseExpression: Parses a list of doubles, supporting "repeat(value, count)" syntax for repeated values.

    3. parseInputFile:
        - Reads and parses the input file, populating an InputParams struct.
        - Checks for required keys and reports missing parameters.
        - Supports assignment of various parameter types and lists.

    4. printInputParams:
        - Utility to print the contents of an InputParams struct for debugging.

    5. PDE Struct:
        - Represents the main PDE configuration, including file paths, model settings, solver options, and parameter vectors.
        - Used to store all simulation configuration after parsing.

    6. extractCoupledData:
        - Extracts coupled interface, condition, and boundary condition data from input vectors.

    7. initializePDE:
        - Initializes a PDE struct from parsed InputParams.
        - Sets default values, assigns parameters, and configures file paths.
        - Handles logic for hybrid discretization, model selection, and coupled interface extraction.

    8. writepde:
        - Serializes the PDE struct to a binary file for use in downstream simulation components.
        - Writes parameter vectors and configuration data in a specific order.

    Usage:
    ------
    - Use parseInputFile to read and parse a PDE application input file.
    - Use initializePDE to create a PDE struct from parsed parameters.
    - Use writepde to serialize the PDE configuration for simulation.
    - Use printInputParams for debugging and inspection of parsed parameters.

    Notes:
    ------
    - The code expects certain required keys to be present in the input file.
    - Error handling is performed for missing parameters and invalid paths.
    - The code supports flexible input formats, including repeated values and nested lists.

*/
#ifndef __READPDEAPP
#define __READPDEAPP

#include <cmath>
#include "../../include/composite_config.hpp"
#include "../../backend/Solution/newton_gmres_cap.hpp"

// Struct to hold all parsed input parameters
struct InputParams {
    std::string pdeappfile;
    std::unordered_map<std::string, std::string> stringParams;
    std::unordered_map<std::string, double> doubleParams;
    std::unordered_map<std::string, int> intParams;

    std::vector<int> interfaceConditions;
    std::vector<int> interfaceFluxmap;
    std::vector<int> boundaryConditions;
    std::vector<int> compositebc;
    std::vector<int> curvedBoundaries;
    std::vector<int> periodicBoundaries1;
    std::vector<int> periodicBoundaries2;
    std::vector<int> cartGridPart;
    std::vector<int> meshAdaptBoundaryConditions;
    std::vector<int> ibsList;  // ibs = [b1, b2, ...] in pdeapp.txt
    std::vector<int> distanceBoundaryConditions;
    
    std::vector<double> dae_dt;
    std::vector<double> dt;
    std::vector<double> tau;
    std::vector<double> physicsParam;
    std::vector<double> physicsParamCases;
    std::vector<double> externalParam;
    std::vector<double> vindx;
    std::vector<double> avparam1, avparam2;       
    std::vector<double> stgib;
    std::vector<double> stgdata;
    std::vector<double> stgparam;
    
    std::vector<std::string> boundaryExprs;    
    std::vector<std::string> curvedBoundaryExprs;    
    std::vector<std::string> periodicExprs1;    
    std::vector<std::string> periodicExprs2;        
    
    std::unordered_set<std::string> foundKeys;
};

// Helper to parse a list of numbers in braces
template <typename T>
std::vector<T> parseList(const std::string& buffer) {
    std::vector<T> result;
    std::regex brace_content("\\[([^\\}]*)\\]");
    std::smatch match;

    if (std::regex_search(buffer, match, brace_content)) {
        std::string content = match[1];
        for (char& ch : content) {
            if (ch == ',' || ch == ';')
                ch = ' ';
        }
        std::istringstream ss(content);
        T value;
        while (ss >> value)
            result.push_back(value);
    }
    return result;
}

// Helper to parse a list of strings in braces
std::vector<std::string> parseStringList(const std::string& buffer) {    
    std::vector<std::string> result;
    std::regex string_regex("\"([^\"]*)\"");
    auto begin = std::sregex_iterator(buffer.begin(), buffer.end(), string_regex);
    auto end = std::sregex_iterator();

    for (auto i = begin; i != end; ++i) {
        result.push_back((*i)[1]);
    }
    return result;
}

std::string trim(const std::string& s) {
    size_t start = s.find_first_not_of(" \t");
    size_t end = s.find_last_not_of(" \t");
    return (start == std::string::npos) ? "" : s.substr(start, end - start + 1);
}

struct ParsedInteractionFile {
    std::vector<double> table;
    std::vector<int> selectors;
    int nfint = 1;
    int maxcondition = 0;
};

static std::vector<int> parseStrictInteractionIntegers(const std::string& text,
                                                       bool requireBrackets)
{
    std::string value = trim(text);
    if (requireBrackets) {
        if (value.size() < 2 || value.front() != '[' || value.back() != ']')
            error("interaction.txt vector values must be enclosed in brackets");
        value = value.substr(1, value.size() - 2);
    } else if (value.find('[') != std::string::npos || value.find(']') != std::string::npos) {
        error("interaction.txt scalar values must be single integers");
    }
    for (char& ch : value) if (ch == ',' || ch == ';') ch = ' ';
    std::istringstream stream(value);
    std::vector<int> result;
    std::string token;
    while (stream >> token) {
        if (!token.empty() && token.front() == '+')
            error("interaction.txt contains an invalid integer");
        std::size_t used = 0;
        long long parsed = 0;
        try { parsed = std::stoll(token, &used); }
        catch (...) { error("interaction.txt contains a non-integer token"); }
        if (used != token.size() || parsed < 0 || parsed >= (1LL << 31))
            error("interaction.txt contains an invalid integer");
        result.push_back(static_cast<int>(parsed));
    }
    if (result.empty()) error("interaction.txt contains an empty value");
    return result;
}

ParsedInteractionFile parseInteractionFile(const std::string& filename, int numdomains,
                                           int localdomain, int ncu)
{
    std::ifstream file(filename);
    if (!file) error("Unable to open interaction file " + filename);
    static const std::vector<std::string> keys = {
        "domains", "type", "interface1", "condition1", "fluxmap1",
        "interface2", "condition2", "fluxmap2"};
    std::vector<std::pair<std::string,std::string>> statements;
    std::string line, buffer;
    while (std::getline(file, line)) {
        const std::size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line.compare(first, 2, "//") == 0) continue;
        buffer += line;
        std::size_t semi = std::string::npos;
        while ((semi = buffer.find(';')) != std::string::npos) {
            const std::string statement = buffer.substr(0, semi);
            buffer.erase(0, semi + 1);
            const std::size_t equals = statement.find('=');
            if (equals == std::string::npos || statement.find('=', equals + 1) != std::string::npos)
                error("interaction.txt statement must contain one '='");
            statements.emplace_back(trim(statement.substr(0, equals)), trim(statement.substr(equals + 1)));
        }
    }
    if (!trim(buffer).empty() || statements.empty() || statements.size() % keys.size() != 0)
        error("interaction.txt has an incomplete interaction record");
    const int records = static_cast<int>(statements.size() / keys.size());
    ParsedInteractionFile parsed;
    parsed.table = {1.0, static_cast<double>(numdomains), static_cast<double>(records)};
    int donatedWidth = 0;
    for (int k = 0; k < records; ++k) {
        std::vector<std::vector<int>> values(keys.size());
        for (std::size_t j = 0; j < keys.size(); ++j) {
            const auto& statement = statements[static_cast<std::size_t>(k) * keys.size() + j];
            if (statement.first != keys[j]) error("interaction.txt keys are unknown, repeated, or out of order");
            values[j] = parseStrictInteractionIntegers(statement.second, j == 0 || j == 4 || j == 7);
            if (j != 0 && j != 4 && j != 7 && values[j].size() != 1)
                error("interaction.txt scalar field must contain one integer");
        }
        if (values[0].size() != 2 || values[0][0] < 1 || values[0][1] < 1 ||
            values[0][0] > numdomains || values[0][1] > numdomains || values[0][0] == values[0][1])
            error("interaction.txt domains field is invalid");
        if (values[1][0] != 1) error("generalized interactions support only type=1");
        for (int side = 0; side < 2; ++side) {
            const int interfaceIndex = side == 0 ? 2 : 5;
            const int conditionIndex = side == 0 ? 3 : 6;
            const int mapIndex = side == 0 ? 4 : 7;
            if (values[interfaceIndex][0] < 1 || values[conditionIndex][0] < 1 || values[mapIndex].empty())
                error("interaction.txt endpoint fields must be positive and maps nonempty");
            if (values[0][side] == localdomain) {
                if (std::find(parsed.selectors.begin(), parsed.selectors.end(), values[interfaceIndex][0]) != parsed.selectors.end())
                    error("interaction.txt reuses an interface selector on one domain");
                parsed.selectors.push_back(values[interfaceIndex][0]);
                parsed.maxcondition = std::max(parsed.maxcondition, values[conditionIndex][0]);
                for (int component : values[mapIndex]) if (component < 1 || component > ncu)
                    error("interaction.txt flux map is outside the local ncu range");
                const int peerMapIndex = side == 0 ? 7 : 4;
                const int width = static_cast<int>(values[peerMapIndex].size());
                if (donatedWidth != 0 && donatedWidth != width)
                    error("interaction.txt violates the one fint output width per domain rule");
                donatedWidth = width; parsed.nfint = width;
            }
        }
        const int n1 = static_cast<int>(values[4].size()), n2 = static_cast<int>(values[7].size());
        parsed.table.push_back(static_cast<double>(9 + n1 + n2));
        parsed.table.push_back(static_cast<double>(values[0][0] - 1));
        parsed.table.push_back(static_cast<double>(values[0][1] - 1));
        parsed.table.push_back(1.0);
        for (int side = 0; side < 2; ++side) {
            const int interfaceIndex = side == 0 ? 2 : 5, conditionIndex = side == 0 ? 3 : 6, mapIndex = side == 0 ? 4 : 7;
            parsed.table.push_back(values[interfaceIndex][0]); parsed.table.push_back(values[conditionIndex][0]); parsed.table.push_back(values[mapIndex].size());
            for (int component : values[mapIndex]) parsed.table.push_back(component - 1);
        }
    }
    return parsed;
}

std::vector<std::string> tokenizeBraceList(const std::string& input) {
    std::vector<std::string> tokens;
    std::string current;
    int parenLevel = 0;

    for (char ch : input) {
        const bool isSpace = (ch == ' ' || ch == '\t' || ch == '\n' || ch == '\r');
        if ((ch == ',' || isSpace) && parenLevel == 0) {
            std::string token = trim(current);
            if (!token.empty())
                tokens.push_back(token);
            current.clear();
        } else {
            if (ch == '(') ++parenLevel;
            else if (ch == ')') --parenLevel;
            current += ch;
        }
    }
    std::string token = trim(current);
    if (!token.empty())
        tokens.push_back(token);
    return tokens;
}

std::vector<double> parseExpression(const std::string& expr) {
    std::string content = expr;

    // Extract content between first { and last }
    size_t lbrace = content.find('[');
    size_t rbrace = content.rfind(']');

    if (lbrace == std::string::npos || rbrace == std::string::npos || lbrace >= rbrace) {        
        error("Error: expression must contain square brackets [...]");
    }

    content = content.substr(lbrace + 1, rbrace - lbrace - 1);

    auto tokens = tokenizeBraceList(content);

    std::regex repeatPattern(R"(repeat\s*\(\s*([\d\.eE\+\-]+)\s*,\s*(\d+)\s*\))");

    std::vector<double> result;
    for (const auto& tok : tokens) {
        std::smatch match;
        if (std::regex_match(tok, match, repeatPattern)) {
            double value = std::stod(match[1]);
            int count = std::stoi(match[2]);
            result.insert(result.end(), count, value);
        } else {
            result.push_back(std::stod(tok));
        }
    }

    return result;
}

std::vector<double> parseMatrixExpression(const std::string& expr, int& nrows, int& ncols) {
    std::string content = expr;
    size_t lbrace = content.find('[');
    size_t rbrace = content.rfind(']');

    if (lbrace == std::string::npos || rbrace == std::string::npos || lbrace >= rbrace)
        error("Error: physicsparamcases must contain square brackets [...]");

    content = content.substr(lbrace + 1, rbrace - lbrace - 1);
    std::vector<std::vector<double>> rows;

    if (content.find('[') != std::string::npos) {
        size_t pos = 0;
        while (true) {
            size_t rowStart = content.find('[', pos);
            if (rowStart == std::string::npos)
                break;
            size_t rowEnd = content.find(']', rowStart);
            if (rowEnd == std::string::npos)
                error("Malformed physicsparamcases row");
            std::string row = "[" + content.substr(rowStart + 1, rowEnd - rowStart - 1) + "]";
            rows.push_back(parseExpression(row));
            pos = rowEnd + 1;
        }
    }
    else {
        std::stringstream ss(content);
        std::string row;
        while (std::getline(ss, row, ';')) {
            row = trim(row);
            if (!row.empty())
                rows.push_back(parseExpression("[" + row + "]"));
        }
    }

    if (rows.empty())
        error("physicsparamcases must contain at least one row");

    nrows = static_cast<int>(rows.size());
    ncols = static_cast<int>(rows[0].size());
    if (ncols <= 0)
        error("physicsparamcases rows must be nonempty");

    std::vector<double> result;
    result.reserve(static_cast<size_t>(nrows) * ncols);
    for (int i = 0; i < nrows; ++i) {
        if (static_cast<int>(rows[i].size()) != ncols)
            error("All physicsparamcases rows must have the same number of parameters");
        result.insert(result.end(), rows[i].begin(), rows[i].end());
    }
    return result;
}

InputParams parseInputFile(const std::string& filename, int mpirank=0) 
{
    InputParams params;
    
    params.pdeappfile = filename;
    
    std::ifstream file(filename);
    std::string line, buffer;

    auto markFound = [&](const std::string& key) {
        params.foundKeys.insert(key);
    };

    auto parseAndAssign = [&](const std::string& full) {
        const std::size_t equals = full.find('=');
        const std::string key = trim(full.substr(0, equals));

        if (key == "compositebc") {
            params.compositebc = exasim::composite::parseBoundaryCodes(
                full.substr(equals + 1, full.find(';', equals) - equals - 1));
            markFound(key);
        }
        else if (key == "compositehdg" || key == "compositebatchsize") {
            const std::string value = full.substr(equals + 1, full.find(';', equals) - equals - 1);
            params.intParams[key] = exasim::composite::parseInteger(
                value, key.c_str(), key == "compositehdg" ? 0 : 1,
                key == "compositehdg" ? 1 : 2147483647);
            markFound(key);
        }
        else if (key == "NewtonGMRESfirst") {
            const std::string value = full.substr(equals + 1, full.find(';', equals) - equals - 1);
            params.intParams[key] = exasim::composite::parseInteger(
                value, "NewtonGMRESfirst", 0, exasim::kNewtonGmresFirstMax);
            markFound(key);
        }
        else if (key == "NewtonGMRESgrowth") {
            const std::string value = full.substr(equals + 1, full.find(';', equals) - equals - 1);
            params.doubleParams[key] = exasim::parseNewtonGmresGrowth(value);
            markFound(key);
        }
        else if (key == "interactionfile") {
            std::regex quoted("^\\s*interactionfile\\s*=\\s*\"([^\"]*)\"\\s*;\\s*$"); std::smatch match;
            if (!std::regex_match(full,match,quoted)) error("interactionfile must be a quoted path");
            params.stringParams[key]=match[1]; markFound(key);
        }
        else if (key == "numdomains") {
            std::regex integer("^\\s*numdomains\\s*=\\s*([0-9]+)\\s*;\\s*$"); std::smatch match;
            if (!std::regex_match(full,match,integer)) error("numdomains must be an integer");
            params.intParams[key]=std::stoi(match[1]); markFound(key);
        }
        else if (key == "boundaryconditions") {
            params.boundaryConditions = parseList<int>(full);
            markFound("boundaryconditions");
        }
        else if (full.find("boundaryexpressions") != std::string::npos) {
            params.boundaryExprs = parseStringList(full);
            markFound("boundaryexpressions");
        }
        else if (full.find("curvedboundaries") != std::string::npos)
            params.curvedBoundaries = parseList<int>(full);
        else if (full.find("curvedboundaryexprs") != std::string::npos)          
            params.curvedBoundaryExprs = parseStringList(full);
        else if (full.find("periodicboundaries1") != std::string::npos)
            params.periodicBoundaries1 = parseList<int>(full);
        else if (full.find("periodicexprs1") != std::string::npos)
            params.periodicExprs1 = parseStringList(full);
        else if (full.find("periodicboundaries2") != std::string::npos)
            params.periodicBoundaries2 = parseList<int>(full);
        else if (full.find("periodicexprs2") != std::string::npos)
            params.periodicExprs2 = parseStringList(full);
        else if (full.find("physicsparamwarmstart") != std::string::npos) {
            std::regex key_val_num("([a-zA-Z0-9_]+)\\s*=\\s*([^;]+)");
            std::smatch match;
            if (std::regex_search(full, match, key_val_num)) {
                params.intParams[match[1]] = static_cast<int>(std::stod(match[2]));
                markFound(match[1]);
            }
        }
        else if (full.find("physicsparamcases") != std::string::npos) {
            int nrows = 0, ncols = 0;
            params.physicsParamCases = parseMatrixExpression(full, nrows, ncols);
            markFound("physicsparamcases");
        }
        else if (full.find("physicsparam") != std::string::npos) {
            params.physicsParam = parseExpression(full);
            markFound("physicsparam");
        }
        else if (key == "tau") {
            params.tau = parseExpression(full);
            markFound("tau");
        }
        else if (key == "dt") {
            params.dt = parseExpression(full);
        }
        else if (key == "dae_dt") {
            params.dae_dt = parseExpression(full);
        }
        else if (full.find("externalparam") != std::string::npos) 
            params.externalParam = parseExpression(full);
        else if (full.find("vindx") != std::string::npos) 
            params.vindx = parseExpression(full);
        else if (full.find("avparam1") != std::string::npos) 
            params.avparam1 = parseExpression(full);
        else if (full.find("avparam2") != std::string::npos) 
            params.avparam2 = parseExpression(full);
        else if (full.find("stgib") != std::string::npos) 
            params.stgib = parseExpression(full);
        else if (full.find("stgdata") != std::string::npos) 
            params.stgdata = parseExpression(full);
        else if (full.find("stgparam") != std::string::npos) 
            params.stgparam = parseExpression(full);
        else if (full.find("cartgridpart") != std::string::npos)
            params.cartGridPart = parseList<int>(full);
        else if (full.find("meshadaptboundaryconditions") != std::string::npos)
            params.meshAdaptBoundaryConditions = parseList<int>(full);
        else if (full.find("distanceboundaryconditions") != std::string::npos)
            params.distanceBoundaryConditions = parseList<int>(full);
        else if (key == "ibs" && full.find('[') != std::string::npos) {
            // ibs = [b1, b2, ...]: save on / integrate over several boundaries.
            params.ibsList = parseList<int>(full);
            if (!params.ibsList.empty()) params.intParams["ibs"] = params.ibsList[0];
            markFound("ibs");
        }
        else if (full.find("interfaceconditions") != std::string::npos)
            params.interfaceConditions = parseList<int>(full);
        else if (full.find("interfacefluxmap") != std::string::npos)
            params.interfaceFluxmap = parseList<int>(full);
        else {
            std::regex key_val_str("([a-zA-Z0-9_]+)\\s*=\\s*\"([^\"]*)\"");
            std::regex key_val_num("([a-zA-Z0-9_]+)\\s*=\\s*([^;]+)");

            std::smatch match;
            if (std::regex_search(full, match, key_val_str)) {
                params.stringParams[match[1]] = match[2];
                markFound(match[1]);
            }
            else if (std::regex_search(full, match, key_val_num)) {
                std::istringstream iss(match[2]);
                double val;
                iss >> val;
                if (match[2].str().find('.') != std::string::npos || match[2].str().find('e') != std::string::npos)
                    params.doubleParams[match[1]] = val;
                else
                    params.intParams[match[1]] = static_cast<int>(val);
                markFound(match[1]);
            }
        }
    };

    while (std::getline(file, line)) {
        if (line.empty()) continue;
        // Skip whole-line // comments: otherwise a comment without ';' is glued onto the next
        // statement and its key no longer matches (e.g. "// note\nibs = [1, 2];").
        const std::size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line.compare(first, 2, "//") == 0) continue;
        buffer += line;
        if (line.find("}") != std::string::npos || line.find(";") != std::string::npos) {
            parseAndAssign(buffer);
            buffer.clear();
        }
    }

    std::vector<std::string> requiredKeys = {
        "model", "modelfile", "meshfile", "discretization",
        "platform", "mpiprocs", "porder", "pgauss", "physicsparam",
        "tau", "boundaryconditions", "boundaryexpressions"
    };

    bool err = false;
    for (const auto& key : requiredKeys) {
        if (params.foundKeys.find(key) == params.foundKeys.end()) {
            std::cerr << "ERROR: Missing required key: " << key << std::endl;
            err = true;
        }
    }

    if (err) error("Input file is missing required parameters. Exiting.\n");    
    else if (mpirank==0) std::cout << "Finished parseInputFile.\n";
    
    return params;
}

void printInputParams(InputParams& params) 
{
    auto printVec = [](const auto& vec, const std::string& name) {
        std::cout << name << ": ";
        for (const auto& v : vec) std::cout << v << " | ";
        std::cout << "\n";
    };

    // Output the contents
    for (const auto& [k, v] : params.stringParams) std::cout << k << ": " << v << "\n";
    for (const auto& [k, v] : params.intParams) std::cout << k << ": " << v << "\n";
    for (const auto& [k, v] : params.doubleParams) std::cout << k << ": " << v << "\n";

    printVec(params.boundaryConditions, "boundaryConditions");
    printVec(params.boundaryExprs, "boundaryExprs");
    printVec(params.curvedBoundaries, "curvedBoundaries");
    printVec(params.curvedBoundaryExprs, "curvedBoundaryExprs");
    printVec(params.periodicBoundaries1, "periodicBoundaries1");
    printVec(params.periodicExprs1, "periodicExprs1");
    printVec(params.periodicBoundaries2, "periodicBoundaries2");
    printVec(params.periodicExprs2, "periodicExprs2");
    printVec(params.dt, "dt");
    printVec(params.dae_dt, "dae_dt");
    printVec(params.tau, "tau");
    printVec(params.physicsParam, "physicsParam");
    printVec(params.physicsParamCases, "physicsParamCases");
    printVec(params.externalParam, "externalParam");
    printVec(params.cartGridPart, "cartGridPart");
    printVec(params.interfaceConditions, "interfaceConditions");
    printVec(params.interfaceFluxmap, "interfaceFluxmap");
}

struct PDE {
    std::string discretization = "ldg";
    std::string exasimpath = "";
    std::string datapath = "";
    std::string datainpath = "";
    std::string dataoutpath = "";
    std::string platform = "cpu";   
    std::string model = "ModelD";
    std::string pdeappfile = "";
    std::string modelfile = "pdemodel.txt";
    std::string meshfile = "mesh.bin";
    std::string xdgfile = "";
    std::string udgfile = "";
    std::string vdgfile = "";
    std::string wdgfile = "";
    std::string uhatfile = "";
    std::string partitionfile = "";
    std::string materialdatabase = "";

    int gendatain = 1;
    int gencode = 1; // 1 for code generation, 0 for no code generation
    int writemeshsol = 1; // 1 for writing mesh solution, 0 for no writing
    int uniformrefinementlevel = 0; // refine the input mesh uniformly this many times
    int interfacetype = 0; // [nonmatching] app.problem[34]: 0 conformal, 1 non-matching
    int modelnumber = 0;
    int builtinmodelID = 0;
    int frontendgenerated = 0;
    int mpiprocs = 1;
    int nd = 1, nc = 1, ncu = 1, ncq = 0, ncp = 0, ncv = 0;
    int nch = 1, ncx = 1, ncw = 0, nce = 0, np=0, nve=0, ne=0;
    int nsca=0, nvec=0, nten=0, nsurf=0, nvqoi=0, ncm=0, nmaterialstate=0, nsurfq=0;
    int neb = 512 * 8;
    int nfb = 512 * 16;
    int elemtype = 1;
    int nodetype = 1;
    int hybrid = 0;
    int compositehdg = 0;
    int compositebatchsize = 1024;
    std::vector<int> compositebc;
    int tdep = 0;
    int wave = 0;
    int linearproblem = 0;
    int subproblem = 0;
    int debugmode = 0;
    int stgNmode = 0;
    int stgchem = 0;
    int porder = 1;
    int pgauss = 2;
    int temporalscheme = 0;
    int torder = 1;
    int nstage = 1;
    int convStabMethod = 0;
    int diffStabMethod = 0;
    int rotatingFrame = 0;
    int viscosityModel = 0;
    int SGSmodel = 0;
    int ALE = 0;
    int AV = 0;
    int AVdistfunction = 0;
    int AVsmoothingIter = 2;
    int AVsmoothingMethod = 0;
    int AVcontinuationIter = 0;
    int frozenAVflag = 1;
    int nonlinearsolver = 0;
    int linearsolver = 0;
    int NewtonIter = 20;
    int GMRESiter = 200;
    int NewtonGMRESfirst = 0;       // GMRES cap for Newton iteration 0 (0: off)
    double NewtonGMRESgrowth = 0.0; // growth of that cap per Newton iteration (0: off)
    int GMRESrestart = 25;
    int GMRESortho = 0;
    int preconditioner = 0;
    int precMatrixType = 0;
    int ppdegree = 0;
    int NLMatrixType = 0;
    int runmode = 0;
    int tdfunc = 1;
    int sourcefunc = 1;
    int matvecorder = 1;
    int RBdim = 5;
    int saveSolFreq = 1;
    int saveSolOpt = 1;
    int timestepOffset = 0;
    int saveSolBouFreq = 0;
    int ibs = 0;               // first boundary of ibsList (kept for app.bin problem[22])
    std::vector<int> ibsList;  // all boundaries to save / integrate Boundary_QoI over
    int saveSolBouLoc = 0;     // SurfaceQuantities at 0 = face nodes, 1 = face Gauss points
    int compudgavg = 0;
    int extFhat = 0;
    int extUhat = 0;
    int extStab = 0;
    int saveParaview = 0;
    int physicsparamwarmstart = 0;
    int saveResNorm = 0;
    int dae_steps = 0;
    int meshAdapt = 0;
    int meshAdaptField = 1;
    int meshAdaptAVComponent = 1;
    int meshAdaptSmoothingPasses = 30;
    int meshAdaptIterations = 1;

    int coupledinterface = 0; 
    int coupledcondition = 0;
    int coupledboundarycondition = 0;    
    int nfint = 1;
    int maxinteractioncondition = 0;
    
    double time = 0.0;
    double NLparam = 0.0;
    double NewtonTol = 1e-6;
    double GMREStol = 1e-3;
    double matvectol = 1e-3;
    double AVHelmholtzCoeff = 1.0;
    double AVcontinuationLogScale = 1.0;
    double AVcoeffStart = 0.0;
    double AVcoeffEnd = 0.0;
    double dae_alpha = 0.0;
    double dae_beta = 0.0;
    double dae_gamma = 0.0;
    double dae_epsilon = 0.0;    
    double meshAdaptAlpha = 0.25;
    double meshAdaptQmin = 0.2;
    double meshAdaptQmax = 0.8;
    double meshAdaptHelmholtzCoeff = 0.02;
    double meshAdaptTargetExponent = 2.0;
    double meshAdaptPoissonRatio = 0.2;
    double meshAdaptYoungModulus = 1.0;
    double meshAdaptMinimumYoungModulus = 1.0e-3;
    double meshAdaptShearScale = 1.0;
    double meshAdaptVolumetricScale = 1.0;
    double meshAdaptForceScale = 1.0;
    double meshAdaptDamping = 1.0;
    double meshAdaptMinimumJacobianRatio = 1.0e-8;
    double meshAdaptHelmholtzTau = 2.0;
    double meshAdaptElasticityTau = 1.0e3;
            
    std::vector<int> interfaceFluxmap;
    std::vector<double> interactions;
    std::vector<int> interactionSelectors;
    std::vector<double> dae_dt;
    std::vector<double> dt;
    std::vector<double> tau;
    std::vector<double> flag;
    std::vector<double> problem;
    std::vector<double> solversparam;
    std::vector<double> factor;
    std::vector<double> physicsparam;    
    std::vector<double> physicsparamcases;
    std::vector<double> externalparam;            
    std::vector<double> vindx;
    std::vector<double> avparam1, avparam2;       
    std::vector<double> stgib;
    std::vector<double> stgdata;
    std::vector<double> stgparam;    
    std::vector<int> meshAdaptBoundaryConditions;
    std::vector<int> distanceBoundaryConditions;
};

void resolveAVContinuation(PDE& pde)
{
    const int n = pde.AVcontinuationIter;
    if (n < 2) return;
    if (!std::isfinite(pde.AVcontinuationLogScale) ||
        !std::isfinite(pde.AVcoeffStart) || !std::isfinite(pde.AVcoeffEnd))
        error("AV continuation parameters must be finite.");

    pde.avparam1.resize(n);
    pde.avparam2.resize(n);
    const double alpha = pde.AVcontinuationLogScale;
    const bool linear = std::abs(alpha) <= 1.0e-14;
    const double denominator = linear ? 1.0 : std::expm1(alpha);
    for (int i = 0; i < n; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(n - 1);
        const double g1 = linear ? (1.0 - t) : std::expm1(alpha * (1.0 - t)) / denominator;
        const double g2 = linear ? t : std::expm1(alpha * t) / denominator;
        pde.avparam1[i] = pde.AVcoeffStart * g1;
        pde.avparam2[i] = pde.AVcoeffEnd * g2;
    }
    pde.avparam1.front() = pde.AVcoeffStart;
    pde.avparam2.front() = 0.0;
    pde.avparam1.back() = 0.0;
    pde.avparam2.back() = pde.AVcoeffEnd;
}

std::vector<double> packAVContinuation(const PDE& pde)
{
    if (pde.avparam1.size() != pde.avparam2.size())
        error("avparam1 and avparam2 must have the same length.");
    std::vector<double> avparam(2 * pde.avparam1.size());
    for (size_t i = 0; i < pde.avparam1.size(); ++i) {
        avparam[2*i] = pde.avparam1[i];
        avparam[2*i + 1] = pde.avparam2[i];
    }
    return avparam;
}

void extractCoupledData(
    const std::vector<int>& interfacecondition,
    const std::vector<int>& boundarycondition,
    std::vector<int>& coupledinterface,
    std::vector<int>& coupledcondition,
    std::vector<int>& coupledboundarycondition)
{
    coupledinterface.clear();
    coupledcondition.clear();
    coupledboundarycondition.clear();

    for (size_t i = 0; i < interfacecondition.size(); ++i) {
        if (interfacecondition[i] > 0) {
            coupledinterface.push_back(static_cast<int>(i));
            coupledcondition.push_back(interfacecondition[i]);
            coupledboundarycondition.push_back(boundarycondition[i]);
        }
    }

    if (coupledinterface.empty()) {
        coupledinterface.push_back(0);
        coupledcondition.push_back(0);
        coupledboundarycondition.push_back(0);
    }

    if (coupledinterface.size() > 1) {
        throw std::runtime_error("Error: Multiple coupled interfaces detected.");
    }
}

template<typename... Args>
std::vector<double> makeDoubleVector(Args... args) {
    return { static_cast<double>(args)... };
}

PDE initializePDE(InputParams& params, int mpirank=0)
{
    if ((params.intParams.count("interfacetype") && params.intParams.at("interfacetype") != 0) ||
        (params.doubleParams.count("interfacetype") && params.doubleParams.at("interfacetype") != 0) ||
        (params.stringParams.count("interactionfile") && !params.stringParams.at("interactionfile").empty()))
        error("Nonmatching interfaces and generalized interactions are not available in this source release.");
    PDE pde;
    
    if (params.stringParams.count("exasimpath")) {
        pde.exasimpath = params.stringParams["exasimpath"];
    }
    if (params.stringParams.count("datapath")) {
        pde.datapath = params.stringParams["datapath"];
    }
    if (params.stringParams.count("model")) {
        pde.model = params.stringParams["model"];
    }
    if (params.stringParams.count("modelfile")) {
        pde.modelfile = params.stringParams["modelfile"];
    }
    if (params.stringParams.count("meshfile")) {
        pde.meshfile = params.stringParams["meshfile"];
    }
    if (params.stringParams.count("xdgfile")) {
        pde.xdgfile = params.stringParams["xdgfile"];
    }
    if (params.stringParams.count("udgfile")) {
        pde.udgfile = params.stringParams["udgfile"];
    }
    if (params.stringParams.count("vdgfile")) {
        pde.vdgfile = params.stringParams["vdgfile"];
    }
    if (params.stringParams.count("wdgfile")) {
        pde.wdgfile = params.stringParams["wdgfile"];
    }
    if (params.stringParams.count("uhatfile")) {
        pde.uhatfile = params.stringParams["uhatfile"];
    }
    if (params.stringParams.count("partitionfile")) {
        pde.partitionfile = params.stringParams["partitionfile"];
    }
    if (params.stringParams.count("materialdatabase")) {
        pde.materialdatabase = params.stringParams["materialdatabase"];
    }
    if (params.stringParams.count("discretization")) {
        pde.discretization = params.stringParams["discretization"];
    }
    if (params.stringParams.count("platform")) {
        pde.platform = params.stringParams["platform"];
    }

    if (params.intParams.count("gendatain")) {
        pde.gendatain = params.intParams["gendatain"];
    }
    if (params.intParams.count("gencode")) {
        pde.gencode = params.intParams["gencode"];
    }
    if (params.intParams.count("writemeshsol")) {
        pde.writemeshsol = params.intParams["writemeshsol"];
    }
    if (params.intParams.count("uniformrefinementlevel")) {
        pde.uniformrefinementlevel = params.intParams["uniformrefinementlevel"];
    }
    if (params.intParams.count("mpiprocs")) {
        pde.mpiprocs = params.intParams["mpiprocs"];
    }
    if (params.intParams.count("debugmode")) {
        pde.debugmode = params.intParams["debugmode"];
    }
    if (params.intParams.count("runmode")) {
        pde.runmode = params.intParams["runmode"];
    }    
    if (params.intParams.count("modelnumber")) {
        pde.modelnumber = params.intParams["modelnumber"];
    }
    if (params.intParams.count("builtinmodelID")) {
        pde.builtinmodelID = params.intParams["builtinmodelID"];
    }
    if (params.intParams.count("nodetype")) {
        pde.nodetype = params.intParams["nodetype"];
    }
    if (params.intParams.count("ncu")) {
        pde.ncu = params.intParams["ncu"];
    }
    if (params.intParams.count("ncv")) {
        pde.ncv = params.intParams["ncv"];
    }
    if (params.intParams.count("ncw")) {
        pde.ncw = params.intParams["ncw"];
    }
    if (params.intParams.count("nmaterialstate")) {
        pde.nmaterialstate = params.intParams["nmaterialstate"];
    }
    if (params.intParams.count("neb")) {
        pde.neb = params.intParams["neb"];
    }
    if (params.intParams.count("nfb")) {
        pde.nfb = params.intParams["nfb"];
    }
    if (params.intParams.count("linearproblem")) {
        pde.linearproblem = params.intParams["linearproblem"];
    }
    if (params.intParams.count("subproblem")) {
        pde.subproblem = params.intParams["subproblem"];
    }
    if (params.intParams.count("saveParaview")) {
        pde.saveParaview = params.intParams["saveParaview"];
    }
    if (params.intParams.count("physicsparamwarmstart")) {
        pde.physicsparamwarmstart = params.intParams["physicsparamwarmstart"];
    }
    if (params.intParams.count("tdep")) {
        pde.tdep = params.intParams["tdep"];
    }
    if (params.intParams.count("wave")) {
        pde.wave = params.intParams["wave"];
    }
    if (params.intParams.count("torder")) {
        pde.torder = params.intParams["torder"];
    }
    if (params.intParams.count("nstage")) {
        pde.nstage = params.intParams["nstage"];
    }
    if (params.intParams.count("porder")) {
        pde.porder = params.intParams["porder"];
    }
    if (params.intParams.count("pgauss")) {
        pde.pgauss = params.intParams["pgauss"];
    }
    if (pde.pgauss < 2 * pde.porder) {
        pde.pgauss = 2 * pde.porder;
    }
    if (params.intParams.count("stgNmode")) {
        pde.stgNmode = params.intParams["stgNmode"];
    }
    // [nonmatching] Fixed zero-based problem slot 34: 0 conformal, 1 non-matching interface.
    if (params.doubleParams.count("interfacetype"))
        error("interfacetype must be the integer 0 (conformal) or 1 (non-matching).");
    if (params.intParams.count("interfacetype")) {
        pde.interfacetype = params.intParams["interfacetype"];
        if (pde.interfacetype != 0 && pde.interfacetype != 1)
            error("interfacetype must be the integer 0 (conformal) or 1 (non-matching).");
    }
    if (params.intParams.count("stgchem")) {
        pde.stgchem = params.intParams["stgchem"];
    }
    if (params.intParams.count("temporalscheme")) {
        pde.temporalscheme = params.intParams["temporalscheme"];
    }
    if (params.intParams.count("convStabMethod")) {
        pde.convStabMethod = params.intParams["convStabMethod"];
    }
    if (params.intParams.count("diffStabMethod")) {
        pde.diffStabMethod = params.intParams["diffStabMethod"];
    }
    if (params.intParams.count("rotatingFrame")) {
        pde.rotatingFrame = params.intParams["rotatingFrame"];
    }
    if (params.intParams.count("viscosityModel")) {
        pde.viscosityModel = params.intParams["viscosityModel"];
    }
    if (params.intParams.count("SGSmodel")) {
        pde.SGSmodel = params.intParams["SGSmodel"];
    }
    if (params.intParams.count("ALE")) {
        pde.ALE = params.intParams["ALE"];
    }
    if (params.intParams.count("AV")) {
        pde.AV = params.intParams["AV"];
    }
    if (params.intParams.count("AVdistfunction")) {
        pde.AVdistfunction = params.intParams["AVdistfunction"];
    }
    if (params.intParams.count("AVsmoothingIter")) {
        pde.AVsmoothingIter = params.intParams["AVsmoothingIter"];
    }
    if (params.intParams.count("AVsmoothingMethod")) {
        pde.AVsmoothingMethod = params.intParams["AVsmoothingMethod"];
    }
    if (params.intParams.count("AVcontinuationIter")) {
        pde.AVcontinuationIter = params.intParams["AVcontinuationIter"];
    }
    if (params.doubleParams.count("AVcontinuationLogScale"))
        pde.AVcontinuationLogScale = params.doubleParams["AVcontinuationLogScale"];
    else if (params.intParams.count("AVcontinuationLogScale"))
        pde.AVcontinuationLogScale = static_cast<double>(params.intParams["AVcontinuationLogScale"]);
    if (params.doubleParams.count("AVcoeffStart"))
        pde.AVcoeffStart = params.doubleParams["AVcoeffStart"];
    else if (params.intParams.count("AVcoeffStart"))
        pde.AVcoeffStart = static_cast<double>(params.intParams["AVcoeffStart"]);
    if (params.doubleParams.count("AVcoeffEnd"))
        pde.AVcoeffEnd = params.doubleParams["AVcoeffEnd"];
    else if (params.intParams.count("AVcoeffEnd"))
        pde.AVcoeffEnd = static_cast<double>(params.intParams["AVcoeffEnd"]);
    if (params.doubleParams.count("AVHelmholtzCoeff")) {
        pde.AVHelmholtzCoeff = params.doubleParams["AVHelmholtzCoeff"];
    }
    if (params.intParams.count("frozenAVflag")) {
        pde.frozenAVflag = params.intParams["frozenAVflag"];
    }
    if (params.intParams.count("nonlinearsolver")) {
        pde.nonlinearsolver = params.intParams["nonlinearsolver"];
    }
    if (params.intParams.count("linearsolver")) {
        pde.linearsolver = params.intParams["linearsolver"];
    }
    if (params.intParams.count("NewtonIter")) {
        pde.NewtonIter = params.intParams["NewtonIter"];
    }
    if (params.intParams.count("GMRESiter")) {
        pde.GMRESiter = params.intParams["GMRESiter"];
    }
    if (params.intParams.count("NewtonGMRESfirst")) {
        pde.NewtonGMRESfirst = params.intParams["NewtonGMRESfirst"];
    }
    if (params.doubleParams.count("NewtonGMRESgrowth"))
        pde.NewtonGMRESgrowth = params.doubleParams["NewtonGMRESgrowth"];
    if (params.intParams.count("GMRESrestart")) {
        pde.GMRESrestart = params.intParams["GMRESrestart"];
    }
    if (params.intParams.count("GMRESortho")) {
        pde.GMRESortho = params.intParams["GMRESortho"];
    }
    if (params.intParams.count("preconditioner")) {
        pde.preconditioner = params.intParams["preconditioner"];
    }
    if (params.intParams.count("precMatrixType")) {
        pde.precMatrixType = params.intParams["precMatrixType"];
    }
    if (params.intParams.count("ppdegree")) {
        pde.ppdegree = params.intParams["ppdegree"];
    }
    if (params.intParams.count("NLMatrixType")) {
        pde.NLMatrixType = params.intParams["NLMatrixType"];
    }
    if (params.intParams.count("runmode")) {
        pde.runmode = params.intParams["runmode"];
    }
    if (params.intParams.count("tdfunc")) {
        pde.tdfunc = params.intParams["tdfunc"];
    }
    if (params.intParams.count("sourcefunc")) {
        pde.sourcefunc = params.intParams["sourcefunc"];
    }
    if (params.intParams.count("matvecorder")) {
        pde.matvecorder = params.intParams["matvecorder"];
    }
    if (params.intParams.count("RBdim")) {
        pde.RBdim = params.intParams["RBdim"];
    }
    if (params.intParams.count("saveSolFreq")) {
        pde.saveSolFreq = params.intParams["saveSolFreq"];
    }
    if (params.intParams.count("saveSolOpt")) {
        pde.saveSolOpt = params.intParams["saveSolOpt"];
    }
    if (params.intParams.count("timestepOffset")) {
        pde.timestepOffset = params.intParams["timestepOffset"];
    }
    if (params.intParams.count("saveSolBouFreq")) {
        pde.saveSolBouFreq = params.intParams["saveSolBouFreq"];
    }
    if (params.intParams.count("ibs")) {
        pde.ibs = params.intParams["ibs"];
    }
    pde.ibsList = params.ibsList;
    if (pde.ibsList.empty() && pde.ibs > 0) pde.ibsList.push_back(pde.ibs);
    if (!pde.ibsList.empty()) pde.ibs = pde.ibsList[0];
    if (params.intParams.count("saveSolBouLoc")) {
        pde.saveSolBouLoc = params.intParams["saveSolBouLoc"];
        if (pde.saveSolBouLoc != 0 && pde.saveSolBouLoc != 1)
            error("saveSolBouLoc must be 0 (face nodes) or 1 (face Gauss points).");
    }
    if (params.intParams.count("compudgavg")) {
        pde.compudgavg = params.intParams["compudgavg"];
    }
    if (params.intParams.count("extFhat")) {
        pde.extFhat = params.intParams["extFhat"];
    }
    if (params.intParams.count("extUhat")) {
        pde.extUhat = params.intParams["extUhat"];
    }
    if (params.intParams.count("extStab")) {
        pde.extStab = params.intParams["extStab"];
    }
    if (params.intParams.count("saveResNorm")) {
        pde.saveResNorm = params.intParams["saveResNorm"];
    }
    if (params.intParams.count("dae_steps")) {
        pde.dae_steps = params.intParams["dae_steps"];
    }
    if (params.intParams.count("meshadaptenabled"))
        pde.meshAdapt = params.intParams["meshadaptenabled"];
    if (params.intParams.count("meshadaptfield"))
        pde.meshAdaptField = params.intParams["meshadaptfield"];
    if (params.intParams.count("meshadaptavcomponent"))
        pde.meshAdaptAVComponent = params.intParams["meshadaptavcomponent"];
    if (params.intParams.count("meshadaptsmoothingpasses"))
        pde.meshAdaptSmoothingPasses = params.intParams["meshadaptsmoothingpasses"];
    if (params.intParams.count("meshadaptiterations"))
        pde.meshAdaptIterations = params.intParams["meshadaptiterations"];
            
    if (params.doubleParams.count("time")) {
        pde.time = params.doubleParams["time"];
    }
    if (params.doubleParams.count("NLparam")) {
        pde.NLparam = params.doubleParams["NLparam"];
    }
    if (params.doubleParams.count("NewtonTol")) {
        pde.NewtonTol = params.doubleParams["NewtonTol"];
    }
    if (params.doubleParams.count("GMREStol")) {
        pde.GMREStol = params.doubleParams["GMREStol"];
    }
    if (params.doubleParams.count("matvectol")) {
        pde.matvectol = params.doubleParams["matvectol"];
    }
    if (params.doubleParams.count("dae_alpha")) {
        pde.dae_alpha = params.doubleParams["dae_alpha"];
    } else if (params.intParams.count("dae_alpha")) {
        pde.dae_alpha = static_cast<double>(params.intParams["dae_alpha"]);
    }
    if (params.doubleParams.count("dae_beta")) {
        pde.dae_beta = params.doubleParams["dae_beta"];
    } else if (params.intParams.count("dae_beta")) {
        pde.dae_beta = static_cast<double>(params.intParams["dae_beta"]);
    }
    if (params.doubleParams.count("dae_gamma")) {
        pde.dae_gamma = params.doubleParams["dae_gamma"];
    } else if (params.intParams.count("dae_gamma")) {
        pde.dae_gamma = static_cast<double>(params.intParams["dae_gamma"]);
    }
    if (params.doubleParams.count("dae_epsilon")) {
        pde.dae_epsilon = params.doubleParams["dae_epsilon"];
    } else if (params.intParams.count("dae_epsilon")) {
        pde.dae_epsilon = static_cast<double>(params.intParams["dae_epsilon"]);
    }
    auto readMeshAdaptDouble = [&](const char* key, double& value) {
        if (params.doubleParams.count(key)) value = params.doubleParams[key];
        else if (params.intParams.count(key)) value = static_cast<double>(params.intParams[key]);
    };
    readMeshAdaptDouble("meshadaptalpha", pde.meshAdaptAlpha);
    readMeshAdaptDouble("meshadaptqmin", pde.meshAdaptQmin);
    readMeshAdaptDouble("meshadaptqmax", pde.meshAdaptQmax);
    readMeshAdaptDouble("meshadaptHelmholtzCoeff", pde.meshAdaptHelmholtzCoeff);
    readMeshAdaptDouble("meshadapttargetexponent", pde.meshAdaptTargetExponent);
    readMeshAdaptDouble("meshadaptpoissonratio", pde.meshAdaptPoissonRatio);
    readMeshAdaptDouble("meshadaptyoungmodulus", pde.meshAdaptYoungModulus);
    readMeshAdaptDouble("meshadaptminimumyoungmodulus", pde.meshAdaptMinimumYoungModulus);
    readMeshAdaptDouble("meshadaptshearscale", pde.meshAdaptShearScale);
    readMeshAdaptDouble("meshadaptvolumetricscale", pde.meshAdaptVolumetricScale);
    readMeshAdaptDouble("meshadaptforcescale", pde.meshAdaptForceScale);
    readMeshAdaptDouble("meshadaptdamping", pde.meshAdaptDamping);
    readMeshAdaptDouble("meshadaptminimumjacobianratio", pde.meshAdaptMinimumJacobianRatio);
    readMeshAdaptDouble("meshadaptHelmholtzTau", pde.meshAdaptHelmholtzTau);
    readMeshAdaptDouble("meshadaptelasticitytau", pde.meshAdaptElasticityTau);
     
    pde.dt = params.dt;
    pde.meshAdaptBoundaryConditions = params.meshAdaptBoundaryConditions;
    pde.distanceBoundaryConditions = params.distanceBoundaryConditions;
    pde.dae_dt = params.dae_dt;
    pde.tau = params.tau;
    pde.physicsparam = params.physicsParam;
    pde.physicsparamcases = params.physicsParamCases;
    if (!pde.physicsparamcases.empty()) {
        if (pde.physicsparam.empty())
            error("physicsparamcases requires a nonempty physicsparam vector");
        if ((pde.physicsparamcases.size() % pde.physicsparam.size()) != 0)
            error("Each physicsparamcases row must have the same length as physicsparam");
    }
    pde.externalparam = params.externalParam;
    pde.vindx = params.vindx;
    pde.avparam1 = params.avparam1;
    pde.avparam2 = params.avparam2;
    resolveAVContinuation(pde);
    pde.stgib = params.stgib;
    pde.stgdata = params.stgdata;
    pde.stgparam = params.stgparam;
    
    if (pde.dt.size() > 0) {if (pde.dt[0]> 0) pde.tdep = 1;}    
    
    if (pde.discretization == "ldg" || pde.discretization == "LDG")
      pde.hybrid = 0;
    else if (pde.discretization == "hdg" || pde.discretization == "HDG")
      pde.hybrid = 1;
            
//     if (pde.model=="ModelC" || pde.model=="modelC") {
//         pde.wave = 0;
//         pde.nc = pde.ncu;
//     } else if (pde.model=="ModelD" || pde.model=="modelD") {     
//         pde.wave = 0;
//         pde.nc = (pde.ncu)*(pde.nd+1);
//     } else if (pde.model=="ModelW" || pde.model=="modelW") {
//         pde.tdep = 1;
//         pde.wave = 1;
//         pde.nc = (pde.ncu)*(pde.nd+1);
//     }
//     pde.ncq = pde.nc - pde.ncu;
//     pde.nch  = pde.ncu;               
        
    pde.interfaceFluxmap = params.interfaceFluxmap;    
    if (params.interfaceConditions.size()>0) {
        std::vector<int> a, b, c;
        extractCoupledData(params.interfaceConditions, params.boundaryConditions, a, b, c);
        pde.coupledinterface = a[0]+1;
        pde.coupledcondition = b[0];
        pde.coupledboundarycondition = c[0];            
    }
    if (params.stringParams.count("interactionfile")) {
        if (std::any_of(params.interfaceConditions.begin(), params.interfaceConditions.end(),
                        [](int value) { return value > 0; }))
            error("generalized interactions cannot be combined with interfaceconditions");
        if (!params.intParams.count("numdomains") || params.intParams["numdomains"] < 2)
            error("interactionfile requires numdomains >= 2");
        if (pde.modelnumber < 1 || pde.modelnumber > params.intParams["numdomains"])
            error("interactionfile requires modelnumber in [1,numdomains]");
        const int localdomain = pde.modelnumber;
        std::filesystem::path interactionPath(params.stringParams["interactionfile"]);
        if (interactionPath.is_relative())
            interactionPath = std::filesystem::path(params.pdeappfile).parent_path() / interactionPath;
        ParsedInteractionFile graph = parseInteractionFile(interactionPath.string(),
            params.intParams["numdomains"], localdomain, pde.ncu);
        for (int selector : graph.selectors) {
            if (selector < 1 || selector > static_cast<int>(params.boundaryExprs.size()) ||
                selector > static_cast<int>(params.boundaryConditions.size()))
                error("interaction.txt interface selector is outside the local boundary list");
            const int boundary = params.boundaryConditions[selector - 1];
            if (boundary <= 0 || std::count(params.boundaryConditions.begin(), params.boundaryConditions.end(), boundary) != 1)
                error("interaction.txt interface selector has a nonunique boundary condition");
        }
        pde.interactions = std::move(graph.table);
        pde.interactionSelectors = std::move(graph.selectors);
        pde.nfint = graph.nfint;
        pde.maxinteractioncondition = graph.maxcondition;
        pde.coupledinterface = pde.coupledcondition = pde.coupledboundarycondition = 0;
        pde.interfaceFluxmap.clear();
        pde.interfacetype = 0;
    }
            
    pde.compositebc = exasim::composite::boundaryCodes(params.compositebc);
    for (auto item : {std::make_pair("compositehdg", &pde.compositehdg),
                      std::make_pair("compositebatchsize", &pde.compositebatchsize)}) {
        double value = *item.second;
        if (params.intParams.count(item.first)) value = params.intParams[item.first];
        if (params.doubleParams.count(item.first)) value = params.doubleParams[item.first];
        *item.second = exasim::composite::integer(value, item.first,
            item.second == &pde.compositehdg ? 0 : 1,
            item.second == &pde.compositehdg ? 1 : 2147483647);
    }
    // Composite mode does not support the nonmatching interface path.
    if (pde.compositehdg &&
        ((params.intParams.count("interfacetype") && params.intParams["interfacetype"] != 0) ||
         (params.doubleParams.count("interfacetype") && params.doubleParams["interfacetype"] != 0) ||
         params.stringParams.count("interfacetype")))
        throw std::invalid_argument("compositehdg does not support nonmatching interfaces");

    pde.flag = makeDoubleVector(
        pde.tdep, pde.wave, pde.linearproblem, pde.debugmode, pde.matvecorder, pde.GMRESortho,
        pde.preconditioner, pde.precMatrixType, pde.NLMatrixType, pde.runmode, pde.tdfunc, pde.sourcefunc,
        pde.modelnumber, pde.extFhat, pde.extUhat, pde.extStab, pde.subproblem, pde.saveParaview,
        pde.physicsparamwarmstart, pde.builtinmodelID, pde.frontendgenerated
    );        
    pde.problem = makeDoubleVector(
        pde.hybrid, 0, pde.temporalscheme, pde.torder, pde.nstage, pde.convStabMethod,
        pde.diffStabMethod, pde.rotatingFrame, pde.viscosityModel, pde.SGSmodel, pde.ALE, pde.AV,
        pde.linearsolver, pde.NewtonIter, pde.GMRESiter, pde.GMRESrestart, pde.RBdim,
        pde.saveSolFreq, pde.saveSolOpt, pde.timestepOffset, pde.stgNmode, pde.saveSolBouFreq, pde.ibs,
        pde.dae_steps, pde.saveResNorm, pde.AVsmoothingIter, pde.frozenAVflag, pde.ppdegree,
        pde.coupledinterface, pde.coupledcondition, pde.coupledboundarycondition, pde.AVdistfunction,
        pde.stgchem, pde.uniformrefinementlevel, pde.interfacetype
    );
    pde.factor = {pde.time, pde.dae_alpha, pde.dae_beta, pde.dae_gamma, pde.dae_epsilon};    
    pde.solversparam = {pde.NewtonTol, pde.GMREStol, pde.matvectol, pde.NLparam};
    exasim::appendNewtonGmres(pde.solversparam, pde.NewtonGMRESfirst, pde.NewtonGMRESgrowth);
    
                    
    // Honor explicit exasimpath values verbatim. Installed layouts commonly live
    // below a checkout path such as .../Exasim/Exasim/build/install; trimming that
    // at the last "Exasim" component points text2code back at the workspace root
    // instead of the install prefix. Only normalize the narrow legacy case where
    // users pass the backend directory itself.
    {
      const std::string rawpath = pde.exasimpath;
      if (!rawpath.empty()) {
        const std::filesystem::path path = std::filesystem::path(rawpath).lexically_normal();
        if (path.filename() == "backend" &&
            std::filesystem::is_directory(path.parent_path() / "backend")) {
          pde.exasimpath = path.parent_path().string();
        } else {
          pde.exasimpath = rawpath;
        }
      } else if (const char* env_prefix = std::getenv("EXASIM_PREFIX");
                 env_prefix && *env_prefix) {
        pde.exasimpath = env_prefix;
        if (mpirank==0) std::cout<<"exasimpath is not set in "<< params.pdeappfile
                                <<" file.\nWe use EXASIM_PREFIX to define exasimpath.\n";
      } else if (std::string(EXASIM_INSTALL_PREFIX).size() > 0) {
        pde.exasimpath = EXASIM_INSTALL_PREFIX;
        if (mpirank==0) std::cout<<"exasimpath is not set in "<< params.pdeappfile
                                <<" file.\nWe use the installed text2code prefix to define exasimpath.\n";
      } else {
        if (mpirank==0) std::cout<<"exasimpath is not set in "<< params.pdeappfile <<" file.\nWe use the working directory to define exasimpath.\n";
        std::filesystem::path cwd = std::filesystem::current_path();
        std::string cwdtrim = trimToSubstringAtLastOccurence(cwd, "Exasim");
        pde.exasimpath = cwdtrim.empty() ? cwd.string() : cwdtrim;
        if (pde.exasimpath == "")
          error("exasimpath is not valid. Please set exasimpath to the correct path of the Exasim source code in pdeapp.txt file.");
      }
    }
    if (mpirank==0) std::cout << "exasimpath = "<<pde.exasimpath<<std::endl;
    
    pde.pdeappfile = params.pdeappfile;    
    if (pde.datapath == "") {      
      string dp = trim_dir(params.pdeappfile);
      if (dp == "") {
        if (mpirank==0) std::cout<<"datapath is not set in "<< params.pdeappfile <<".\nWe set datapath to the working directory.\n";
        pde.datapath = std::filesystem::current_path();    
      }
      else {
        if (mpirank==0) std::cout<<"datapath is not set in the input file "<< params.pdeappfile <<".\nWe set datapath by using the path of the input file.\n";
        pde.datapath = dp;    
      }
    }        
    if (mpirank==0) std::cout << "datapath = "<<pde.datapath<<std::endl;
        
    if (pde.modelnumber<=0) {
      //pde.datainpath = make_path(pde.exasimpath, "build/datain");
      //pde.dataoutpath = make_path(pde.exasimpath, "build/dataout");      
      pde.datainpath = make_path(pde.datapath, "datain");
      pde.dataoutpath = make_path(pde.datapath, "dataout");      
    } else if (pde.modelnumber>0) {
      //pde.datainpath = make_path(pde.exasimpath, "build/datain" + std::to_string(pde.modelnumber));
      //pde.dataoutpath = make_path(pde.exasimpath, "build/dataout" + std::to_string(pde.modelnumber));
      pde.datainpath = make_path(pde.datapath, "datain" + std::to_string(pde.modelnumber));
      pde.dataoutpath = make_path(pde.datapath, "dataout" + std::to_string(pde.modelnumber));
    }
    
    if (mpirank==0) std::cout << "Finished initializePDE.\n";
    
    if (pde.debugmode==1) printInputParams(params);
    
    return pde;
}

void writepde(const PDE& pde, const std::string& filename) 
{    
    std::vector<double> avparam = packAVContinuation(pde);
    const std::vector<double> avfilterparam = {
        static_cast<double>(pde.AVsmoothingMethod), pde.AVHelmholtzCoeff};
    const std::vector<double> meshadaptparam = {
        static_cast<double>(pde.meshAdapt), static_cast<double>(pde.meshAdaptField),
        static_cast<double>(pde.meshAdaptAVComponent), static_cast<double>(pde.meshAdaptSmoothingPasses),
        static_cast<double>(pde.meshAdaptIterations), pde.meshAdaptAlpha, pde.meshAdaptQmin,
        pde.meshAdaptQmax, pde.meshAdaptHelmholtzCoeff, pde.meshAdaptTargetExponent,
        pde.meshAdaptPoissonRatio, pde.meshAdaptYoungModulus, pde.meshAdaptMinimumYoungModulus,
        pde.meshAdaptShearScale, pde.meshAdaptVolumetricScale, pde.meshAdaptForceScale,
        pde.meshAdaptDamping, pde.meshAdaptMinimumJacobianRatio, pde.meshAdaptHelmholtzTau,
        pde.meshAdaptElasticityTau};

    std::vector<double> ndims(40, 0.0);
    ndims[0] = pde.mpiprocs;
    ndims[1] = pde.nd;
    ndims[5] = pde.nc;
    ndims[6] = pde.ncu;
    ndims[7] = pde.ncq;
    ndims[8] = pde.ncp;
    ndims[9] = pde.ncv;
    ndims[10] = pde.nch;
    ndims[11] = pde.ncx;
    ndims[12] = pde.nce;
    ndims[13] = pde.ncw;
    ndims[14] = pde.nsca;
    ndims[15] = pde.nvec;
    ndims[16] = pde.nten;
    ndims[17] = pde.nsurf;
    ndims[18] = pde.nvqoi;
    ndims[19] = pde.ncm;
    ndims[20] = pde.nsurfq;
    ndims[23] = exasim::composite::integer(pde.compositehdg, "compositehdg", 0, 1);
    ndims[24] = exasim::composite::integer(pde.compositebatchsize, "compositebatchsize", 1, 2147483647);
    exasim::composite::encodeBoundaryCodes(ndims,pde.compositebc);

    std::vector<double> nsize(30, 0.0);
    nsize[0] = ndims.size();
    nsize[1] = pde.flag.size();
    nsize[2] = pde.problem.size();
    nsize[3] = pde.externalparam.size();
    nsize[4] = pde.dt.size();
    nsize[5] = pde.factor.size();
    nsize[6] = pde.physicsparam.size();
    nsize[7] = pde.solversparam.size();
    nsize[8] = pde.tau.size();
    nsize[9] = pde.stgdata.size();
    nsize[10] = pde.stgparam.size();
    nsize[11] = pde.stgib.size();
    nsize[12] = pde.vindx.size();
    nsize[13] = pde.dae_dt.size();
    nsize[14] = pde.interfaceFluxmap.size();
    nsize[15] = avparam.size();
    nsize[19] = avfilterparam.size();
    nsize[20] = meshadaptparam.size();
    nsize[21] = pde.meshAdaptBoundaryConditions.size();
    nsize[22] = pde.distanceBoundaryConditions.size();
    std::vector<double> bououtparam(1, static_cast<double>(pde.saveSolBouLoc));
    for (int b : pde.ibsList) if (b > 0) bououtparam.push_back(static_cast<double>(b));
    nsize[23] = bououtparam.size();
    nsize[24] = pde.interactions.size();

    std::ofstream file(filename, std::ios::binary);
    if (!file) throw std::runtime_error("Cannot open file for writing.");

    auto writeVector = [&](const std::vector<double>& vec) {
        file.write(reinterpret_cast<const char*>(vec.data()), vec.size() * sizeof(double));
    };

    double len = (double)nsize.size();
    file.write(reinterpret_cast<const char*>(&len), sizeof(double));
    if (!nsize.empty()) writeVector(nsize);
    if (!ndims.empty()) writeVector(ndims);
    if (!pde.flag.empty()) writeVector(pde.flag);
    if (!pde.problem.empty()) writeVector(pde.problem);
    if (!pde.externalparam.empty()) writeVector(pde.externalparam);
    if (!pde.dt.empty()) writeVector(pde.dt);
    if (!pde.factor.empty()) writeVector(pde.factor);
    if (!pde.physicsparam.empty()) writeVector(pde.physicsparam);
    if (!pde.solversparam.empty()) writeVector(pde.solversparam);
    if (!pde.tau.empty()) writeVector(pde.tau);
    if (!pde.stgdata.empty()) writeVector(pde.stgdata);
    if (!pde.stgparam.empty()) writeVector(pde.stgparam);
    if (!pde.stgib.empty()) writeVector(pde.stgib);

    if (!pde.vindx.empty()) {
        std::vector<double> vindx(pde.vindx.begin(), pde.vindx.end());
        for (auto& v : vindx) v -= 1;
        writeVector(vindx);
    }

    if (!pde.dae_dt.empty()) writeVector(pde.dae_dt);

    if (!pde.interfaceFluxmap.empty()) {
        std::vector<double> map(pde.interfaceFluxmap.begin(), pde.interfaceFluxmap.end());
        for (auto& v : map) v -= 1;
        writeVector(map);
    }

    if (!avparam.empty()) {
        writeVector(avparam);
    }
    writeVector(avfilterparam);
    writeVector(meshadaptparam);
    if (!pde.meshAdaptBoundaryConditions.empty()) {
        std::vector<double> bcs(pde.meshAdaptBoundaryConditions.begin(), pde.meshAdaptBoundaryConditions.end());
        writeVector(bcs);
    }
    if (!pde.distanceBoundaryConditions.empty()) {
        std::vector<double> boundaries(pde.distanceBoundaryConditions.begin(), pde.distanceBoundaryConditions.end());
        writeVector(boundaries);
    }
    writeVector(bououtparam);
    writeVector(pde.interactions);

    file.close();
    if (!pde.physicsparamcases.empty()) {
        const size_t nparam = pde.physicsparam.size();
        const size_t ncases = pde.physicsparamcases.size() / nparam;
        std::filesystem::path sweepfile = std::filesystem::path(filename).parent_path() / "physicsparamcases.bin";
        std::ofstream sweep(sweepfile.string(), std::ios::binary);
        if (!sweep) throw std::runtime_error("Cannot open physicsparamcases.bin for writing.");
        double header[2] = {static_cast<double>(ncases), static_cast<double>(nparam)};
        sweep.write(reinterpret_cast<const char*>(header), sizeof(header));
        sweep.write(reinterpret_cast<const char*>(pde.physicsparamcases.data()),
                    pde.physicsparamcases.size() * sizeof(double));
        sweep.close();
        std::cout << "Finished writing physicsparam sweep to " << sweepfile.string() << std::endl;
    }
    std::cout << "Finished writing pde to " << filename << std::endl;
}
    
#endif
